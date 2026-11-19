//! Reading a Sanger trace file (`.ab1`).
//!
//! What comes back from a sequencing provider is an ABIF file per reaction:
//! the base calls, a quality score for each, and the run's own labels. Ori
//! reads the parts that bear on "is my construct right?" and ignores the
//! chromatogram traces themselves, which are for looking at rather than
//! deciding with.
//!
//! **The quality scores are the point.** A base call on its own is a guess
//! with no error bar, and the first and last stretch of every trace is close
//! to noise. Verifying a construct against untrimmed calls produces
//! differences that are not in the DNA, and a team that is told its plasmid
//! is wrong when it is right stops believing the tool. So the scores come
//! back alongside the bases, and [`good_range`] says which part of the read
//! is worth believing.
//!
//! The format: four bytes of magic, a version, and then a directory entry
//! describing the directory itself — the entries are 28 bytes each, naming a
//! four-letter tag and a number, and pointing at their data. Everything is
//! big-endian, and data of four bytes or less is stored **in the offset
//! field** instead of being pointed at, a detail that produces garbage rather
//! than an error when it is missed.

/// Why a file could not be read.
#[derive(Debug, Clone, PartialEq)]
pub struct TraceError(pub String);

impl std::fmt::Display for TraceError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for TraceError {}

/// One sequencing reaction, as far as Ori cares.
#[derive(Debug, Clone, PartialEq)]
pub struct Trace {
    /// What to call it: the sample name in the file, or the file's own name
    /// when it has none. This is what a person recognises their reaction by.
    pub name: String,
    /// The base calls, as called.
    pub bases: Vec<u8>,
    /// Phred quality per base, the same length as `bases`. Empty when the
    /// file carries none, which some instruments' output does not.
    pub quality: Vec<u8>,
    /// When the run happened, if the file says.
    pub run: Option<String>,
}

impl Trace {
    /// The stretch of this read to verify against, as `[from, to)`.
    ///
    /// Trimmed by quality where the file has scores. Where it has none — an
    /// older instrument's output, which `310.ab1` in Biopython's fixtures
    /// really is — the whole read comes back rather than nothing: verifying
    /// against all of it and saying the scores were missing is honest, while
    /// an empty range would silently verify against no bases at all and call
    /// the construct unread.
    pub fn usable(&self) -> (usize, usize) {
        if self.quality.len() == self.bases.len() && !self.quality.is_empty() {
            good_range(&self.quality, GOOD_Q)
        } else {
            (0, self.bases.len())
        }
    }

    /// Does this trace carry usable quality scores? False for a file with no
    /// quality block and for one whose block is all zeros, which means the
    /// same thing.
    pub fn scored(&self) -> bool {
        !self.quality.is_empty()
    }

    /// Mean quality over the stretch worth believing.
    pub fn mean_quality(&self, from: usize, to: usize) -> Option<f64> {
        let q = self.quality.get(from..to)?;
        if q.is_empty() {
            return None;
        }
        Some(q.iter().map(|&x| x as f64).sum::<f64>() / q.len() as f64)
    }
}

/// Phred score at which a base is believed: Q20 is one error in a hundred,
/// the usual line for calling a Sanger base reliable.
pub const GOOD_Q: u8 = 20;

/// The stretch of a read worth believing, as `[from, to)`.
///
/// Mott's trimming: each base scores the difference between the error rate
/// allowed and its own, so good bases earn and bad ones spend, and the
/// best-earning run wins. It is the standard answer and it has the property
/// that matters — a single bad base inside a good stretch does not cut the
/// read in two, while a run of them does.
///
/// With no scores there is nothing to trim by and this returns an empty
/// range, which is not the same as "no good bases" — see [`Trace::usable`],
/// which is what callers should ask.
pub fn good_range(quality: &[u8], min_q: u8) -> (usize, usize) {
    if quality.is_empty() {
        return (0, 0);
    }
    let allowed = 10f64.powf(-(min_q as f64) / 10.0);
    let (mut best, mut best_range) = (0.0f64, (0usize, 0usize));
    let (mut run, mut start) = (0.0f64, 0usize);
    for (i, &q) in quality.iter().enumerate() {
        let score = allowed - 10f64.powf(-(q as f64) / 10.0);
        if run <= 0.0 {
            // The run so far has earned nothing; start again here.
            run = score.max(0.0);
            start = i;
        } else {
            run += score;
        }
        if run > best {
            best = run;
            best_range = (start, i + 1);
        }
    }
    best_range
}

/// Read an ABIF file.
pub fn parse(data: &[u8], filename: &str) -> Result<Trace, TraceError> {
    if data.len() < ROOT_AT + ENTRY_LEN || &data[..4] != b"ABIF" {
        return Err(TraceError("not an .ab1 file (no ABIF header)".into()));
    }
    // The root entry follows the magic and the version, at byte 6, and
    // points at the rest. (Not byte 26: that was read off a description of
    // the header's *size* and every real instrument file refused to load
    // until `tools/trace_check.py` compared one against Biopython.)
    let root = Entry::read(data, ROOT_AT).ok_or_else(|| TraceError("truncated .ab1 header".into()))?;
    if &root.name != b"tdir" {
        return Err(TraceError("damaged .ab1: the directory is not where it should be".into()));
    }
    let mut dir = Vec::new();
    for i in 0..root.count as usize {
        let at = root.offset as usize + i * ENTRY_LEN;
        match Entry::read(data, at) {
            Some(e) => dir.push(e),
            // A directory running off the end of the file is worth saying
            // plainly: the download was cut short.
            None => return Err(TraceError(format!("truncated .ab1: entry {} of {} is past the end", i + 1, root.count))),
        }
    }

    let find = |tag: &[u8; 4], num: i32| dir.iter().find(|e| &e.name == tag && e.number == num);
    // PBAS.1 is what the basecaller said; PBAS.2 is what a person edited it
    // to. Ori verifies against the instrument's own calls: an edited trace is
    // somebody's opinion, and the point here is evidence.
    let bases = find(b"PBAS", 1)
        .or_else(|| find(b"PBAS", 2))
        .and_then(|e| e.bytes(data))
        .ok_or_else(|| TraceError("no base calls in this .ab1 (no PBAS block)".into()))?
        .to_vec();
    if bases.is_empty() {
        return Err(TraceError("the .ab1 holds no base calls".into()));
    }
    let quality = find(b"PCON", 1)
        .or_else(|| find(b"PCON", 2))
        .and_then(|e| e.bytes(data))
        .map(|b| b.to_vec())
        .unwrap_or_default();
    // Scores that don't line up with the calls are worse than none: they
    // would trim the wrong part of the read.
    //
    // A block of all zeros is also no scores. Some older instruments write
    // the field without ever filling it in — Biopython's `310.ab1` fixture
    // is 868 real bases with a quality block of nothing but zeros — and
    // taking that at face value says every base is a coin toss, which would
    // report a perfectly good read as unusable.
    let scored = quality.len() == bases.len() && quality.iter().any(|&q| q > 0);
    let quality = if scored { quality } else { Vec::new() };

    let name = find(b"SMPL", 1)
        .and_then(|e| e.pascal_string(data))
        .filter(|s| !s.trim().is_empty())
        .unwrap_or_else(|| filename.trim_end_matches(".ab1").to_string());
    let date = find(b"RUND", 1).and_then(|e| e.date(data));
    let time = find(b"RUNT", 1).and_then(|e| e.time(data));
    let run = match (date, time) {
        (Some(d), Some(t)) => Some(format!("{d} {t}")),
        (d, t) => d.or(t),
    };

    Ok(Trace { name, bases, quality, run })
}

const ENTRY_LEN: usize = 28;

/// Where the entry describing the directory sits: after `ABIF` and the
/// two-byte version.
const ROOT_AT: usize = 6;

/// One directory entry: a tag, a number, and where its data is.
struct Entry {
    name: [u8; 4],
    number: i32,
    count: i32,
    size: i32,
    offset: i32,
    /// Where this entry itself sits, which is what the inline case needs.
    at: usize,
}

impl Entry {
    fn read(data: &[u8], at: usize) -> Option<Entry> {
        let e = data.get(at..at + ENTRY_LEN)?;
        Some(Entry {
            name: [e[0], e[1], e[2], e[3]],
            number: i32::from_be_bytes([e[4], e[5], e[6], e[7]]),
            count: i32::from_be_bytes([e[12], e[13], e[14], e[15]]),
            size: i32::from_be_bytes([e[16], e[17], e[18], e[19]]),
            offset: i32::from_be_bytes([e[20], e[21], e[22], e[23]]),
            at,
        })
    }

    /// The entry's raw data.
    ///
    /// Four bytes or fewer are held *in* the offset field rather than pointed
    /// at by it. Reading those as a pointer gives a plausible-looking slice
    /// from somewhere else in the file, so this is checked first.
    fn bytes<'a>(&self, data: &'a [u8]) -> Option<&'a [u8]> {
        let size = usize::try_from(self.size).ok()?;
        if size <= 4 {
            // The data field of this very entry, 20 bytes in.
            let start = self.at + 20;
            return data.get(start..start + size);
        }
        let at = usize::try_from(self.offset).ok()?;
        data.get(at..at + size)
    }

    fn pascal_string(&self, data: &[u8]) -> Option<String> {
        let b = self.bytes(data)?;
        // pString: one length byte, then the characters.
        let (len, rest) = b.split_first()?;
        let s = rest.get(..*len as usize)?;
        Some(String::from_utf8_lossy(s).trim().to_string())
    }

    /// A `date` element: year, month, day.
    fn date(&self, data: &[u8]) -> Option<String> {
        let b = self.bytes(data)?;
        let y = i16::from_be_bytes([*b.first()?, *b.get(1)?]);
        Some(format!("{y:04}-{:02}-{:02}", b.get(2)?, b.get(3)?))
    }

    /// A `time` element: hour, minute, second, hundredths.
    fn time(&self, data: &[u8]) -> Option<String> {
        let b = self.bytes(data)?;
        Some(format!("{:02}:{:02}:{:02}", b.first()?, b.get(1)?, b.get(2)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build an ABIF file, so the tests exercise the real layout rather than
    /// whatever the reader happens to expect. Written from the format's own
    /// rules — a header, a directory, and data after it — which is the only
    /// way to check a reader when no real instrument file is to hand.
    struct Item {
        tag: [u8; 4],
        number: i32,
        kind: u16,
        count: i32,
        data: Vec<u8>,
    }

    struct Abif {
        entries: Vec<Item>,
    }

    impl Abif {
        fn new() -> Abif {
            Abif { entries: vec![] }
        }

        /// `kind` is the ABIF element type: 2 = byte, 2 = char for our
        /// purposes, 18 = pString, 10 = date, 11 = time.
        fn add(mut self, tag: &[u8; 4], number: i32, kind: u16, count: i32, data: &[u8]) -> Abif {
            self.entries.push(Item { tag: *tag, number, kind, count, data: data.to_vec() });
            self
        }

        fn build(self) -> Vec<u8> {
            let n = self.entries.len();
            // Header (128 bytes, by convention), then data, then the
            // directory — the order is free, since everything is pointed at.
            let mut out = vec![0u8; 128];
            out[..4].copy_from_slice(b"ABIF");
            out[4..6].copy_from_slice(&101i16.to_be_bytes());

            let mut blocks = Vec::new();
            for Item { data, .. } in &self.entries {
                if data.len() <= 4 {
                    blocks.push(None); // held inline, in the entry itself
                } else {
                    blocks.push(Some(out.len() as i32));
                    out.extend_from_slice(data);
                }
            }
            let dir_at = out.len() as i32;
            for (i, Item { tag, number, kind, count, data }) in self.entries.iter().enumerate() {
                let mut e = Vec::with_capacity(ENTRY_LEN);
                e.extend_from_slice(tag);
                e.extend_from_slice(&number.to_be_bytes());
                e.extend_from_slice(&kind.to_be_bytes());
                e.extend_from_slice(&1u16.to_be_bytes()); // element size
                e.extend_from_slice(&count.to_be_bytes());
                e.extend_from_slice(&(data.len() as i32).to_be_bytes());
                match blocks[i] {
                    Some(at) => e.extend_from_slice(&at.to_be_bytes()),
                    None => {
                        let mut inline = data.clone();
                        inline.resize(4, 0);
                        e.extend_from_slice(&inline);
                    }
                }
                e.extend_from_slice(&0i32.to_be_bytes()); // data handle
                out.extend_from_slice(&e);
            }

            // The root entry at byte 26 describes the directory itself.
            let mut root = Vec::new();
            root.extend_from_slice(b"tdir");
            root.extend_from_slice(&1i32.to_be_bytes());
            root.extend_from_slice(&1023u16.to_be_bytes());
            root.extend_from_slice(&(ENTRY_LEN as u16).to_be_bytes());
            root.extend_from_slice(&(n as i32).to_be_bytes());
            root.extend_from_slice(&((n * ENTRY_LEN) as i32).to_be_bytes());
            root.extend_from_slice(&dir_at.to_be_bytes());
            root.extend_from_slice(&0i32.to_be_bytes());
            out[ROOT_AT..ROOT_AT + ENTRY_LEN].copy_from_slice(&root);
            out
        }
    }

    fn a_file(bases: &[u8], quality: &[u8]) -> Vec<u8> {
        Abif::new()
            .add(b"PBAS", 1, 2, bases.len() as i32, bases)
            .add(b"PCON", 1, 2, quality.len() as i32, quality)
            .add(b"SMPL", 1, 18, 1, b"\x07clone12")
            .add(b"RUND", 1, 10, 1, &[0x07, 0xEA, 11, 19])
            .add(b"RUNT", 1, 11, 1, &[9, 30, 15, 0])
            .build()
    }

    #[test]
    fn the_calls_the_scores_and_the_labels_come_back() {
        let bases = b"ACGTACGTACGTTTTACGT";
        let quality: Vec<u8> = (0..bases.len()).map(|i| 10 + i as u8).collect();
        let t = parse(&a_file(bases, &quality), "r1.ab1").unwrap();
        assert_eq!(t.bases, bases.to_vec());
        assert_eq!(t.quality, quality);
        assert_eq!(t.name, "clone12");
        assert_eq!(t.run.as_deref(), Some("2026-11-19 09:30:15"));
    }

    /// The detail that produces garbage rather than an error when missed:
    /// four bytes or fewer live *in* the entry, not at the end of a pointer.
    #[test]
    fn a_short_block_is_read_from_inside_its_own_entry() {
        let f = Abif::new()
            .add(b"PBAS", 1, 2, 4, b"ACGT")
            .add(b"PCON", 1, 2, 4, &[30, 31, 32, 33])
            .build();
        let t = parse(&f, "tiny.ab1").unwrap();
        assert_eq!(t.bases, b"ACGT".to_vec());
        assert_eq!(t.quality, vec![30, 31, 32, 33]);
        // No sample name in the file, so the file's own name stands in.
        assert_eq!(t.name, "tiny");
    }

    /// Scores that don't line up with the calls would trim the wrong part of
    /// the read, which is worse than having none.
    #[test]
    fn quality_of_the_wrong_length_is_dropped_rather_than_used() {
        let f = Abif::new()
            .add(b"PBAS", 1, 2, 8, b"ACGTACGT")
            .add(b"PCON", 1, 2, 3, &[30, 30, 30])
            .build();
        let t = parse(&f, "x.ab1").unwrap();
        assert_eq!(t.bases.len(), 8);
        assert!(t.quality.is_empty());
    }

    #[test]
    fn a_file_that_is_not_a_trace_says_so() {
        assert!(parse(b"LOCUS  something", "x.gb").is_err());
        assert!(parse(b"", "x.ab1").is_err());
        // An ABIF header with nothing behind it.
        let mut truncated = a_file(b"ACGTACGT", &[30; 8]);
        truncated.truncate(60);
        assert!(parse(&truncated, "x.ab1").is_err());
        // Right format, no base calls.
        let empty = Abif::new().add(b"SMPL", 1, 18, 1, b"\x02hi").build();
        assert!(parse(&empty, "x.ab1").unwrap_err().to_string().contains("base calls"));
    }

    /// Trimming is the whole reason the scores are read at all: a trace is
    /// noise at both ends, and verifying a construct against the noise
    /// invents differences that are not in the DNA.
    #[test]
    fn the_noisy_ends_of_a_read_are_trimmed_off() {
        let mut q = vec![5u8; 30]; // unreadable start
        q.extend(std::iter::repeat_n(40u8, 600)); // the real read
        q.extend(std::iter::repeat_n(6u8, 200)); // signal running out
        let (from, to) = good_range(&q, GOOD_Q);
        assert!((28..=32).contains(&from), "trimmed start at {from}");
        assert!((628..=634).contains(&to), "trimmed end at {to}");
    }

    /// One bad base in a good stretch is a miscall, not a reason to throw
    /// away everything after it.
    #[test]
    fn a_single_bad_base_does_not_split_a_good_read() {
        let mut q = vec![40u8; 400];
        q[200] = 2;
        assert_eq!(good_range(&q, GOOD_Q), (0, 400));
        // But a run of them does end the read.
        let mut q2 = vec![40u8; 400];
        for x in q2.iter_mut().skip(200) {
            *x = 2;
        }
        let (_, to) = good_range(&q2, GOOD_Q);
        assert!((195..=205).contains(&to), "ended at {to}");
    }

    /// With no scores at all there is nothing to trim by, and a made-up
    /// window would be worse than none.
    #[test]
    fn no_scores_means_no_claim_about_where_the_read_is_good() {
        assert_eq!(good_range(&[], GOOD_Q), (0, 0));
    }

    /// An all-zero quality block is a block the instrument never filled in,
    /// and reading it as "every base is a coin toss" throws away a read that
    /// is perfectly good. Found by comparing against Biopython on a real
    /// 310 instrument file: 868 bases, every score zero.
    #[test]
    fn a_quality_block_of_nothing_but_zeros_is_no_scores_at_all() {
        let bases = vec![b'A'; 40];
        let f = Abif::new()
            .add(b"PBAS", 1, 2, 40, &bases)
            .add(b"PCON", 1, 2, 40, &[0u8; 40])
            .build();
        let t = parse(&f, "old310.ab1").unwrap();
        assert!(!t.scored());
        assert_eq!(t.usable(), (0, 40), "a real read must not be trimmed to nothing");
    }

    /// An older instrument writes no quality block at all. Trimming that to
    /// nothing would report a construct as unread when there is a perfectly
    /// good read of it in hand; the honest answer is the whole read, and a
    /// note that the scores were missing.
    #[test]
    fn a_trace_with_no_scores_is_used_whole_rather_than_discarded() {
        let f = Abif::new().add(b"PBAS", 1, 2, 8, b"ACGTACGT").build();
        let t = parse(&f, "old.ab1").unwrap();
        assert!(!t.scored());
        assert_eq!(t.usable(), (0, 8));
        // And a scored one is trimmed.
        let mut q = vec![4u8; 10];
        q.extend(std::iter::repeat_n(40u8, 90));
        let bases = vec![b'A'; 100];
        let f2 = Abif::new()
            .add(b"PBAS", 1, 2, 100, &bases)
            .add(b"PCON", 1, 2, 100, &q)
            .build();
        let t2 = parse(&f2, "new.ab1").unwrap();
        assert!(t2.scored());
        assert_eq!(t2.usable(), (10, 100));
    }
}
