//! SnapGene `.dna` reader.
//!
//! The format is undocumented, so this follows the community
//! reverse-engineering (the same structure Biopython's `SnapGeneIO` reads) and
//! is checked against real files produced by SnapGene itself.
//!
//! A file is a flat series of packets:
//!
//! ```text
//! | type: u8 | length: u32 big-endian | body: length bytes | ...
//! ```
//!
//! The first packet must be type 9, a 14-byte "cookie" starting with the
//! ASCII `SnapGene`, which is what identifies the file. Of the twenty-odd
//! packet types only four matter here:
//!
//! - **0** the sequence: one flags byte (bit 0 set = circular) then ASCII bases.
//! - **10** the features, as XML.
//! - **6** the notes, as XML (where the description lives).
//! - **5** the saved primers, as XML.
//!
//! The rest hold things Ori recomputes anyway (enzyme sets, alignments,
//! history, which are also often xz-compressed) and are skipped.
//!
//! Two details of the XML cost more work than they look like they should:
//!
//! - Text values are HTML embedded in XML, so `&lt;i&gt;bla&lt;/i&gt;`
//!   arrives as `<i>bla</i>` after XML unescaping and has to be flattened to
//!   `bla`. [`plain_text`] does that, including HTML comments
//!   (`<!--StartFragment-->`) and a second round of entities.
//! - A feature's range is 1-based and *inclusive*, and SnapGene writes a
//!   feature through the origin as a descending range (`3925-2`). That maps
//!   straight onto Ori's own convention, where `end <= start` means the region
//!   wraps.

use quick_xml::Reader;
use quick_xml::events::{BytesStart, Event};

use crate::dna;
use crate::plasmid::{Feature, LoadError, Plasmid, Strand, clean_qualifier, feature_label};

const COOKIE: u8 = 9;
const SEQUENCE: u8 = 0;
const PRIMERS: u8 = 5;
const NOTES: u8 = 6;
const FEATURES: u8 = 10;

/// A saved primer (SnapGene keeps these in the file; Ori shows them as hits).
#[derive(Debug, Clone, PartialEq)]
pub struct SavedPrimer {
    pub name: String,
    pub seq: Vec<u8>,
    pub description: String,
}

/// Does this look like a SnapGene file? Checks the leading cookie packet.
pub fn is_snapgene(data: &[u8]) -> bool {
    data.len() > 13 && data[0] == COOKIE && u32::from_be_bytes([data[1], data[2], data[3], data[4]]) >= 14 && &data[5..13] == b"SnapGene"
}

/// Walk the packets, stopping at the first truncated one.
fn packets(data: &[u8]) -> impl Iterator<Item = (u8, &[u8])> {
    let mut off = 0usize;
    std::iter::from_fn(move || {
        let head = data.get(off..off + 5)?;
        let len = u32::from_be_bytes([head[1], head[2], head[3], head[4]]) as usize;
        let body = data.get(off + 5..off + 5 + len)?;
        off += 5 + len;
        Some((head[0], body))
    })
}

/// Read a `.dna` file. SnapGene stores no name inside the file, so the name
/// comes from the filename.
pub fn parse(data: &[u8], fallback_name: &str) -> Result<Plasmid, LoadError> {
    if !is_snapgene(data) {
        return Err(LoadError("not a SnapGene file".into()));
    }
    let mut seq: Option<Vec<u8>> = None;
    let mut circular = false;
    let mut features_xml: Option<&[u8]> = None;
    let mut notes_xml: Option<&[u8]> = None;

    // Collect first and interpret after: features need the sequence length,
    // and nothing guarantees the order the packets come in.
    for (kind, body) in packets(data) {
        match kind {
            SEQUENCE if seq.is_none() => {
                let (&flags, bases) = body.split_first().ok_or_else(|| LoadError("empty sequence packet".into()))?;
                circular = flags & 1 != 0;
                seq = Some(dna::clean(bases));
            }
            FEATURES => features_xml = Some(body),
            NOTES => notes_xml = Some(body),
            _ => {}
        }
    }

    let seq = seq.ok_or_else(|| LoadError("SnapGene file has no sequence".into()))?;
    crate::plasmid::validate_seq(&seq)?;
    let n = seq.len();

    let features = match features_xml {
        Some(xml) => read_features(xml, n, circular)?,
        None => vec![],
    };
    let description = match notes_xml {
        Some(xml) => read_description(xml)?,
        None => String::new(),
    };

    Ok(Plasmid { name: fallback_name.to_string(), description, seq, circular, features })
}

/// The primers stored in a `.dna` file, in file order.
pub fn saved_primers(data: &[u8]) -> Vec<SavedPrimer> {
    packets(data)
        .filter(|(k, _)| *k == PRIMERS)
        .flat_map(|(_, xml)| read_primers(xml).unwrap_or_default())
        .collect()
}

fn xml_error(e: impl std::fmt::Display) -> LoadError {
    LoadError(format!("SnapGene XML: {e}"))
}

/// An attribute's value, XML-unescaped.
fn attr(e: &BytesStart, name: &str) -> Option<String> {
    let a = e.try_get_attribute(name).ok().flatten()?;
    Some(a.unescape_value().ok()?.into_owned())
}

/// `<Features>` → Ori features. Segments are 1-based inclusive, and descending
/// when the feature runs through the origin.
fn read_features(xml: &[u8], n: usize, circular: bool) -> Result<Vec<Feature>, LoadError> {
    let mut rd = Reader::from_reader(xml);
    let mut out: Vec<Feature> = Vec::new();
    // The feature being built: kind, name, strand, segment bounds, qualifiers.
    let mut kind = String::new();
    let mut name = String::new();
    let mut strand = Strand::None;
    let mut segs: Vec<(usize, usize)> = Vec::new();
    let mut quals: Vec<(String, String)> = Vec::new();
    let mut qname = String::new();
    let mut open = false;

    loop {
        let ev = rd.read_event().map_err(xml_error)?;
        let (e, closing) = match &ev {
            Event::Start(e) => (e, false),
            Event::Empty(e) => (e, true),
            Event::End(e) if e.local_name().as_ref() == b"Feature" => {
                if open {
                    if let Some((start, end)) = bounds(&segs, n, circular) {
                        quals.retain(|(k, _)| k != "label");
                        let label = if name.is_empty() { feature_label(&kind, &quals) } else { name.clone() };
                        let mut qualifiers = vec![("label".to_string(), label.clone())];
                        qualifiers.extend(quals.drain(..));
                        out.push(Feature {
                            kind: if kind.is_empty() { "misc_feature".into() } else { kind.clone() },
                            label,
                            start,
                            end,
                            strand,
                            qualifiers,
                        });
                    }
                    open = false;
                }
                continue;
            }
            Event::Eof => break,
            _ => continue,
        };
        match e.local_name().as_ref() {
            b"Feature" => {
                kind = attr(e, "type").unwrap_or_default();
                name = attr(e, "name").map(|s| plain_text(&s)).unwrap_or_default();
                // 1 forward, 2 reverse, 3 both; absent means no direction, and
                // Ori draws those as a blunt arc rather than an arrow.
                strand = match attr(e, "directionality").as_deref() {
                    Some("1") | Some("3") => Strand::Forward,
                    Some("2") => Strand::Reverse,
                    _ => Strand::None,
                };
                segs.clear();
                quals.clear();
                open = true;
                // A `<Feature .../>` with no segments carries no location.
                if closing {
                    open = false;
                }
            }
            b"Segment" if open => {
                // Gap segments are drawing hints, not sequence.
                if attr(e, "type").as_deref() == Some("gap") {
                    continue;
                }
                if let Some(r) = attr(e, "range")
                    && let Some((a, b)) = r.split_once('-')
                    && let (Ok(a), Ok(b)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>())
                    && a >= 1
                    && b >= 1
                {
                    segs.push((a - 1, b));
                }
            }
            b"Q" if open => qname = attr(e, "name").unwrap_or_default(),
            b"V" if open && !qname.is_empty() => {
                let v = attr(e, "text")
                    .map(|s| plain_text(&s))
                    .or_else(|| attr(e, "int"))
                    .or_else(|| attr(e, "predef"))
                    .unwrap_or_default();
                // SnapGene separates the segments of a split translation with
                // commas; the protein itself is continuous.
                let v = if qname == "translation" { v.replace(',', "") } else { v };
                let v = clean_qualifier(&qname, &v);
                if v.is_empty() {
                    continue;
                }
                match quals.iter_mut().find(|(k, _)| *k == qname) {
                    Some((_, old)) => {
                        old.push(' ');
                        old.push_str(&v);
                    }
                    None => quals.push((qname.clone(), v)),
                }
            }
            _ => {}
        }
    }
    Ok(out)
}

/// Overall bounds of a feature's segments, or `None` if they don't fit `n`.
///
/// One segment is used as it stands, so a descending (origin-crossing) range
/// survives. Several segments are a join, and like GenBank's `join(..)` Ori
/// keeps only the outer bounds.
fn bounds(segs: &[(usize, usize)], n: usize, circular: bool) -> Option<(usize, usize)> {
    // A descending range means "through the origin", which a linear molecule
    // doesn't have. Such a feature is dropped rather than kept as an empty one.
    let fits = |&(s, e): &(usize, usize)| s < n && e <= n && (circular || s < e);
    match segs {
        [] => None,
        [one] => fits(one).then_some(*one),
        many => {
            let ok: Vec<_> = many.iter().filter(|s| fits(s)).collect();
            let start = ok.iter().map(|s| s.0).min()?;
            let end = ok.iter().map(|s| s.1).max()?;
            (start < end).then_some((start, end))
        }
    }
}

/// `<Notes>` → the plasmid description, preferring `Description` over `Comments`.
fn read_description(xml: &[u8]) -> Result<String, LoadError> {
    let mut rd = Reader::from_reader(xml);
    let mut want = "";
    let mut buf = String::new();
    let mut found: Vec<(&str, String)> = Vec::new();
    loop {
        match rd.read_event().map_err(xml_error)? {
            Event::Start(e) => {
                buf.clear();
                want = match e.local_name().as_ref() {
                    b"Description" => "Description",
                    b"Comments" => "Comments",
                    _ => "",
                }
            }
            Event::Text(t) if !want.is_empty() => buf.push_str(&t.decode().map_err(xml_error)?),
            // An entity reference is its own event, so it splits the text
            // around it. Put it back and let `plain_text` decode it.
            Event::GeneralRef(r) if !want.is_empty() => {
                buf.push('&');
                buf.push_str(&r.decode().map_err(xml_error)?);
                buf.push(';');
            }
            Event::End(_) => {
                if !want.is_empty() {
                    // XML-unescape first, which is what exposes the HTML
                    // inside, then flatten that HTML.
                    let text = clean_qualifier("note", &plain_text(&decode_entities(&buf)));
                    if !text.is_empty() {
                        found.push((want, text));
                    }
                }
                want = "";
                buf.clear();
            }
            Event::Eof => break,
            _ => {}
        }
    }
    let pick = |k: &str| found.iter().find(|(t, _)| *t == k).map(|(_, v)| v.clone());
    Ok(pick("Description").or_else(|| pick("Comments")).unwrap_or_default())
}

/// `<Primers>` → the saved primers.
fn read_primers(xml: &[u8]) -> Result<Vec<SavedPrimer>, LoadError> {
    let mut rd = Reader::from_reader(xml);
    let mut out = Vec::new();
    loop {
        match rd.read_event().map_err(xml_error)? {
            Event::Start(e) | Event::Empty(e) if e.local_name().as_ref() == b"Primer" => {
                let seq = dna::clean(attr(&e, "sequence").unwrap_or_default().as_bytes());
                if seq.is_empty() {
                    continue;
                }
                let name = attr(&e, "name").map(|s| plain_text(&s)).unwrap_or_default();
                out.push(SavedPrimer {
                    name: if name.is_empty() { format!("primer {}", out.len() + 1) } else { name },
                    seq,
                    description: attr(&e, "description").map(|s| clean_qualifier("note", &plain_text(&s))).unwrap_or_default(),
                });
            }
            Event::Eof => break,
            _ => {}
        }
    }
    Ok(out)
}

/// Flatten the HTML that SnapGene stores inside XML text: drop tags and
/// comments, then decode the entities that were escaped twice.
pub fn plain_text(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while let Some(k) = rest.find('<') {
        out.push_str(&rest[..k]);
        let tail = &rest[k..];
        if let Some(c) = tail.strip_prefix("<!--") {
            match c.find("-->") {
                Some(e) => rest = &c[e + 3..],
                // Unterminated comment: nothing usable follows.
                None => return decode_entities(&out),
            }
        } else {
            match tail.find('>') {
                Some(e) => rest = &tail[e + 1..],
                // A bare `<` that isn't a tag; keep it and stop looking.
                None => {
                    out.push_str(tail);
                    return decode_entities(&out);
                }
            }
        }
    }
    out.push_str(rest);
    decode_entities(&out)
}

/// The handful of HTML entities that turn up in these files.
fn decode_entities(s: &str) -> String {
    if !s.contains('&') {
        return s.to_string();
    }
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while let Some(k) = rest.find('&') {
        out.push_str(&rest[..k]);
        let tail = &rest[k..];
        let named = tail[1..].find(';').and_then(|f| {
            let name = &tail[1..1 + f];
            let ch = match name {
                "amp" => Some('&'),
                "lt" => Some('<'),
                "gt" => Some('>'),
                "quot" => Some('"'),
                "apos" => Some('\''),
                "nbsp" => Some(' '),
                _ => match name.strip_prefix("#x").or_else(|| name.strip_prefix("#X")) {
                    Some(hex) => u32::from_str_radix(hex, 16).ok().and_then(char::from_u32),
                    None => name.strip_prefix('#')?.parse().ok().and_then(char::from_u32),
                },
            }?;
            Some((ch, 2 + f))
        });
        match named {
            Some((ch, past)) => {
                out.push(ch);
                rest = &tail[past..];
            }
            None => {
                out.push('&');
                rest = &tail[1..];
            }
        }
    }
    out.push_str(rest);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a minimal `.dna` file, the way SnapGene lays one out.
    fn build(seq: &str, circular: bool, features: &str, notes: &str) -> Vec<u8> {
        let mut out = Vec::new();
        let mut packet = |kind: u8, body: &[u8]| {
            out.push(kind);
            out.extend_from_slice(&(body.len() as u32).to_be_bytes());
            out.extend_from_slice(body);
        };
        let mut cookie = b"SnapGene".to_vec();
        cookie.extend_from_slice(&[0, 1, 0, 14, 0, 16]);
        packet(COOKIE, &cookie);
        let mut dna = vec![if circular { 1 } else { 0 }];
        dna.extend_from_slice(seq.as_bytes());
        packet(SEQUENCE, &dna);
        packet(FEATURES, features.as_bytes());
        packet(NOTES, notes.as_bytes());
        out
    }

    #[test]
    fn reads_sequence_topology_and_features() {
        let f = "<Features nextValidID=\"2\">\
            <Feature recentID=\"0\" name=\"fwd\" type=\"CDS\" directionality=\"1\">\
              <Segment range=\"3-11\" type=\"standard\"/>\
              <Q name=\"product\"><V text=\"&lt;html&gt;&lt;body&gt;&lt;i&gt;a&lt;/i&gt; thing&lt;/body&gt;&lt;/html&gt;\"/></Q>\
              <Q name=\"codon_start\"><V int=\"1\"/></Q>\
            </Feature>\
            <Feature recentID=\"1\" name=\"rev\" type=\"promoter\" directionality=\"2\">\
              <Segment range=\"12-18\" type=\"standard\"/>\
            </Feature>\
            <Feature recentID=\"2\" name=\"plain\" type=\"terminator\">\
              <Segment range=\"5-7\" type=\"standard\"/>\
            </Feature>\
          </Features>";
        let notes = "<Notes><Type>Synthetic</Type>\
            <Description>&lt;html&gt;&lt;body&gt;a test plasmid&lt;/body&gt;&lt;/html&gt;</Description></Notes>";
        let data = build("aaatgaaatagcccgggaat", true, f, &notes);

        assert!(is_snapgene(&data));
        let p = parse(&data, "mine.dna").unwrap();
        assert_eq!(p.name, "mine.dna");
        assert_eq!(p.description, "a test plasmid");
        assert!(p.circular);
        assert_eq!(p.seq, b"AAATGAAATAGCCCGGGAAT");

        assert_eq!(p.features.len(), 3);
        let cds = &p.features[0];
        assert_eq!((cds.kind.as_str(), cds.label.as_str(), cds.start, cds.end, cds.strand), ("CDS", "fwd", 2, 11, Strand::Forward));
        assert_eq!(p.feature_seq(cds), b"ATGAAATAG");
        // The HTML inside the qualifier is flattened, and `label` comes first.
        assert_eq!(cds.qualifiers[0], ("label".into(), "fwd".into()));
        assert_eq!(cds.qualifiers[1], ("product".into(), "a thing".into()));
        assert_eq!(cds.qualifiers[2], ("codon_start".into(), "1".into()));

        assert_eq!(p.features[1].strand, Strand::Reverse);
        // No directionality means no direction, not forward.
        assert_eq!(p.features[2].strand, Strand::None);
    }

    #[test]
    fn a_descending_range_wraps_the_origin() {
        let f = "<Features><Feature name=\"over\" type=\"misc_feature\">\
            <Segment range=\"18-2\" type=\"standard\"/></Feature></Features>";
        let p = parse(&build("aaatgaaatagcccgggaat", true, f, "<Notes/>"), "x").unwrap();
        let w = &p.features[0];
        assert_eq!((w.start, w.end), (17, 2));
        assert_eq!(p.region_len(w.start, w.end), 5);
        assert_eq!(p.subseq(w.start, w.end), b"AATAA");
    }

    #[test]
    fn a_linear_file_stays_linear_and_bad_ranges_are_dropped() {
        let f = "<Features>\
            <Feature name=\"past the end\" type=\"misc_feature\"><Segment range=\"5-99\"/></Feature>\
            <Feature name=\"no segments\" type=\"misc_feature\"/>\
            <Feature name=\"wraps, with nothing to wrap round\" type=\"misc_feature\"><Segment range=\"9-3\"/></Feature>\
            <Feature name=\"ok\" type=\"misc_feature\"><Segment range=\"1-4\"/></Feature>\
          </Features>";
        let p = parse(&build("acgtacgtacgt", false, f, "<Notes/>"), "x").unwrap();
        assert!(!p.circular);
        assert_eq!(p.features.len(), 1);
        assert_eq!((p.features[0].label.as_str(), p.features[0].start, p.features[0].end), ("ok", 0, 4));

        // The same descending range is a real feature on a circular molecule.
        let q = parse(&build("acgtacgtacgt", true, f, "<Notes/>"), "x").unwrap();
        assert_eq!(q.features.len(), 2);
        assert_eq!((q.features[0].start, q.features[0].end), (8, 3));
        assert_eq!(q.region_len(8, 3), 7);
    }

    #[test]
    fn several_segments_keep_the_outer_bounds() {
        let f = "<Features><Feature name=\"split\" type=\"CDS\" directionality=\"2\">\
            <Segment range=\"9-12\"/>\
            <Segment name=\"signal sequence\" range=\"5-8\"/>\
            <Segment range=\"1-2\" type=\"gap\"/>\
            <Q name=\"translation\"><V text=\"MSI,HPE\"/></Q>\
          </Feature></Features>";
        let p = parse(&build("acgtacgtacgt", true, f, "<Notes/>"), "x").unwrap();
        let s = &p.features[0];
        // The gap segment is ignored, so the bounds are 5..12, not 1..12.
        assert_eq!((s.start, s.end), (4, 12));
        // The comma marking the split in the translation is dropped.
        assert_eq!(s.qualifiers.iter().find(|(k, _)| k == "translation").unwrap().1, "MSIHPE");
    }

    #[test]
    fn rejects_what_isnt_a_snapgene_file() {
        assert!(!is_snapgene(b"LOCUS  pTEST"));
        assert!(!is_snapgene(&[]));
        assert!(parse(b"LOCUS pTEST", "x").is_err());
        // The cookie alone, with no sequence packet.
        let mut only_cookie = vec![COOKIE, 0, 0, 0, 14];
        only_cookie.extend_from_slice(b"SnapGene\0\x01\0\x0e\0\x10");
        assert!(parse(&only_cookie, "x").is_err());
    }

    #[test]
    fn a_truncated_file_still_gives_what_it_has() {
        let full = build("acgtacgtacgt", true, "<Features><Feature name=\"f\" type=\"CDS\"><Segment range=\"1-6\"/></Feature></Features>", "<Notes/>");
        // Cut inside the notes packet: the sequence and features survive.
        let p = parse(&full[..full.len() - 10], "x").unwrap();
        assert_eq!(p.len(), 12);
        assert_eq!(p.features.len(), 1);
    }

    #[test]
    fn flattens_html_and_entities() {
        assert_eq!(plain_text("<html><body>&#946;-lactamase</body></html>"), "β-lactamase");
        assert_eq!(plain_text("<html><body><!--StartFragment-->ori of RP4<!--EndFragment-->&#10;&#10;</body></html>"), "ori of RP4\n\n");
        assert_eq!(plain_text("a &amp; b"), "a & b");
        assert_eq!(plain_text("5 &lt; 7"), "5 < 7");
        // Not entities, and not tags: left alone rather than eaten.
        assert_eq!(plain_text("100% &not-an-entity"), "100% &not-an-entity");
        assert_eq!(plain_text("a < b"), "a < b");
    }
}
