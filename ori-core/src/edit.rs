//! Sequence editing with annotations kept in sync.
//!
//! Every edit is a single primitive: replace `[start, end)` with `insert`.
//! Deletion is `insert = ""`, insertion is `start == end`. Feature
//! coordinates are remapped so annotations stay on the bases they described:
//!
//! - edits strictly inside a feature grow or shrink it (a point mutation in a
//!   CDS keeps the CDS);
//! - edits that cover a feature entirely remove it;
//! - edits that overlap one end trim it;
//! - an insertion exactly on a feature boundary goes outside the feature.

use crate::dna;
use crate::plasmid::{Feature, Plasmid, region_len};

/// What happened to the annotations during an edit.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct EditReport {
    /// Labels of features that were deleted because the edit covered them.
    pub removed: Vec<String>,
    /// Labels of features that lost bases at one end.
    pub trimmed: Vec<String>,
    /// The inserted bases' new location `[start, end)` (empty for deletions).
    pub inserted: (usize, usize),
}

#[derive(Debug, Clone, PartialEq)]
pub struct EditError(pub String);

impl std::fmt::Display for EditError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for EditError {}

impl Plasmid {
    /// Replace `[start, end)` (may wrap the origin on circular plasmids) with
    /// `insert`, which is cleaned to IUPAC letters first.
    pub fn replace(&mut self, start: usize, end: usize, insert: &[u8]) -> Result<EditReport, EditError> {
        let insert = dna::clean(insert);
        if let Some(&bad) = insert.iter().find(|&&b| !b"ACGTURYSWKMBDHVN".contains(&b)) {
            return Err(EditError(format!("{:?} is not a DNA letter", bad as char)));
        }
        let n = self.len();
        if start > n || end > n {
            return Err(EditError(format!("region {}..{} is outside the {n} bp sequence", start + 1, end)));
        }
        let wraps = end < start;
        if wraps && !self.circular {
            return Err(EditError("a linear sequence has no region through the origin".into()));
        }
        let removed_len = region_len(n, self.circular, start, end);
        if removed_len >= n && insert.is_empty() {
            return Err(EditError("can't delete the entire sequence".into()));
        }

        if !wraps {
            return Ok(self.replace_linear(start, end, &insert));
        }
        // Through the origin: drop the head [0, end), then replace the tail.
        let mut a = self.replace_linear(0, end, b"");
        let tail = start - end;
        let b = self.replace_linear(tail, self.len(), &insert);
        a.removed.extend(b.removed);
        a.trimmed.retain(|l| !a.removed.contains(l));
        for l in b.trimmed {
            if !a.trimmed.contains(&l) && !a.removed.contains(&l) {
                a.trimmed.push(l);
            }
        }
        a.inserted = b.inserted;
        Ok(a)
    }

    /// Delete `[start, end)`.
    pub fn delete(&mut self, start: usize, end: usize) -> Result<EditReport, EditError> {
        self.replace(start, end, b"")
    }

    /// Insert before position `at` (0-based; `at == len` appends).
    pub fn insert(&mut self, at: usize, bases: &[u8]) -> Result<EditReport, EditError> {
        self.replace(at, at, bases)
    }

    /// Core primitive on a non-wrapping range `s <= e`.
    fn replace_linear(&mut self, s: usize, e: usize, insert: &[u8]) -> EditReport {
        let n = self.len();
        let w = e - s;
        let l = insert.len();
        let delta = l as i64 - w as i64;
        let new_n = (n as i64 + delta) as usize;
        let mut report = EditReport { inserted: (s, s + l), ..Default::default() };

        let shift = |x: usize| -> usize { (x as i64 + delta) as usize };
        let circular = self.circular;
        let mut kept = Vec::with_capacity(self.features.len());
        for mut f in std::mem::take(&mut self.features) {
            let flen = region_len(n, circular, f.start, f.end);
            // Offset of the edit from the feature's start, walking forward.
            let rel = (s + n - f.start) % n.max(1);
            let inside = if w == 0 {
                rel > 0 && rel < flen // strict interior for a pure insertion
            } else {
                rel + w <= flen && w < flen
            };
            let covered = w > 0 && {
                let back = (f.start + n - s) % n.max(1); // feature start relative to edit
                back + flen <= w && back < w
            };

            if covered {
                push_unique(&mut report.removed, &f.label);
                continue;
            }
            if inside {
                if f.start >= e && !(w == 0 && f.start == s) {
                    f.start = shift(f.start);
                }
                if f.end >= e && f.end != 0 {
                    f.end = shift(f.end);
                }
            } else {
                let (fs, fe) = (f.start, f.end);
                f.start = if fs < s {
                    fs
                } else if fs >= e {
                    shift(fs)
                } else {
                    s + l
                };
                f.end = if fe <= s {
                    fe
                } else if fe > e {
                    shift(fe)
                } else {
                    s
                };
                let overlapped = (fs >= s && fs < e) || (fe > s && fe <= e);
                if overlapped && w > 0 {
                    push_unique(&mut report.trimmed, &f.label);
                }
            }
            if new_n > 0 {
                if f.start >= new_n {
                    f.start %= new_n;
                }
                if f.end > new_n {
                    f.end %= new_n;
                }
            }
            if region_len(new_n, circular, f.start, f.end) == 0 && f.start != f.end {
                push_unique(&mut report.removed, &f.label);
                continue;
            }
            if f.start == f.end {
                push_unique(&mut report.removed, &f.label);
                continue;
            }
            kept.push(f);
        }
        self.features = kept;
        self.seq.splice(s..e, insert.iter().copied());
        report
    }

    /// Substitute single bases in place.
    ///
    /// Nothing moves, so unlike [`Plasmid::replace`] no annotation is trimmed,
    /// removed or renumbered — which is the whole reason this exists. Rewriting
    /// a CDS's codons through `replace` would cover the CDS entirely and so
    /// delete the very feature being rewritten.
    ///
    /// Positions are top-strand and may repeat; the last one written wins.
    /// Either every substitution applies or none does.
    pub fn substitute(&mut self, changes: &[(usize, u8)]) -> Result<EditReport, EditError> {
        let n = self.len();
        for &(pos, base) in changes {
            if pos >= n {
                return Err(EditError(format!("position {} is outside the {n} bp sequence", pos + 1)));
            }
            let b = base.to_ascii_uppercase();
            if !b"ACGTURYSWKMBDHVN".contains(&b) {
                return Err(EditError(format!("{:?} is not a DNA letter", base as char)));
            }
        }
        for &(pos, base) in changes {
            self.seq[pos] = base.to_ascii_uppercase();
        }
        // The span touched, so a caller can show what changed. Features are
        // untouched: there is nothing to report about them.
        let inserted = match (changes.iter().map(|c| c.0).min(), changes.iter().map(|c| c.0).max()) {
            (Some(lo), Some(hi)) => (lo, hi + 1),
            _ => (0, 0),
        };
        Ok(EditReport { inserted, ..Default::default() })
    }

    /// Add an annotation (returns its index).
    pub fn add_feature(&mut self, f: Feature) -> usize {
        self.features.push(f);
        self.features.len() - 1
    }
}

/// Gene + CDS pairs share a label; report each name once.
fn push_unique(v: &mut Vec<String>, label: &str) {
    if !v.iter().any(|l| l == label) {
        v.push(label.to_string());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::Strand;

    fn feat(label: &str, start: usize, end: usize) -> Feature {
        Feature {
            kind: "misc_feature".into(),
            label: label.into(),
            start,
            end,
            strand: Strand::Forward,
            qualifiers: vec![("label".into(), label.into())],
        }
    }

    /// 20 bp circular test plasmid: A before [5,10), B over [8,15), W through the origin [17,3).
    fn plasmid() -> Plasmid {
        Plasmid {
            name: "t".into(),
            description: String::new(),
            seq: b"AAAAACCCCCGGGGGTTTTT".to_vec(),
            circular: true,
            features: vec![feat("A", 5, 10), feat("B", 8, 15), feat("W", 17, 3)],
        }
    }

    fn span(p: &Plasmid, l: &str) -> Option<(usize, usize)> {
        p.features.iter().find(|f| f.label == l).map(|f| (f.start, f.end))
    }

    #[test]
    fn insertion_shifts_downstream_and_grows_containing() {
        let mut p = plasmid();
        let r = p.insert(7, b"tt").unwrap(); // inside A only
        assert_eq!(p.seq, b"AAAAACCTTCCCGGGGGTTTTT");
        assert_eq!(r.inserted, (7, 9));
        assert_eq!(span(&p, "A"), Some((5, 12)));
        assert_eq!(span(&p, "B"), Some((10, 17)));
        assert_eq!(span(&p, "W"), Some((19, 3)));
        assert!(r.removed.is_empty() && r.trimmed.is_empty());
    }

    #[test]
    fn insertion_on_boundary_goes_outside() {
        let mut p = plasmid();
        p.insert(5, b"GG").unwrap(); // right at A's start
        assert_eq!(span(&p, "A"), Some((7, 12)));
        let mut p = plasmid();
        p.insert(10, b"GG").unwrap(); // right at A's end
        assert_eq!(span(&p, "A"), Some((5, 10)));
        assert_eq!(span(&p, "B"), Some((8, 17))); // but inside B
    }

    #[test]
    fn point_mutation_keeps_feature() {
        let mut p = plasmid();
        let r = p.replace(5, 6, b"T").unwrap();
        assert_eq!(&p.seq[..7], b"AAAAATC");
        assert_eq!(span(&p, "A"), Some((5, 10)));
        assert!(r.removed.is_empty() && r.trimmed.is_empty());
    }

    #[test]
    fn deletion_trims_and_removes() {
        let mut p = plasmid();
        let r = p.delete(4, 11).unwrap(); // covers A, trims B's start
        assert_eq!(p.seq, b"AAAAGGGGTTTTT");
        assert_eq!(r.removed, vec!["A"]);
        assert_eq!(r.trimmed, vec!["B"]);
        assert_eq!(span(&p, "A"), None);
        assert_eq!(span(&p, "B"), Some((4, 8)));
        assert_eq!(span(&p, "W"), Some((10, 3)));
        assert_eq!(p.feature_seq(&p.features[0]), b"GGGG");
    }

    #[test]
    fn edits_through_the_origin() {
        // Delete [18, 2) on a circle: 2 bases at the end, 2 at the start.
        let mut p = plasmid();
        let r = p.delete(18, 2).unwrap();
        assert_eq!(p.seq, b"AAACCCCCGGGGGTTT");
        assert_eq!(span(&p, "A"), Some((3, 8)));
        assert_eq!(span(&p, "W"), Some((15, 1)));
        assert_eq!(p.subseq(15, 1), b"TA");
        assert!(r.removed.is_empty());
        // Replacement through the origin lands at the end of the sequence.
        let mut p = plasmid();
        let r = p.replace(19, 1, b"GGG").unwrap();
        assert_eq!(p.seq, b"AAAACCCCCGGGGGTTTTGGG");
        assert_eq!(r.inserted, (18, 21));
    }

    #[test]
    fn whole_feature_replaced_is_removed_but_neighbours_kept() {
        let mut p = plasmid();
        let r = p.replace(5, 10, b"AAA").unwrap();
        assert_eq!(r.removed, vec!["A"]);
        assert_eq!(span(&p, "B"), Some((8, 13)));
    }

    #[test]
    fn substitution_keeps_every_annotation_where_it_was() {
        let mut p = plasmid();
        let before = p.features.clone();
        // Change bases right across A, which a replace of the same span would
        // have deleted.
        let r = p.substitute(&[(5, b'T'), (6, b'g'), (9, b'A')]).unwrap();
        assert_eq!(p.seq, b"AAAAATGCCAGGGGGTTTTT");
        assert_eq!(p.len(), 20);
        assert_eq!(p.features, before);
        assert_eq!(r.inserted, (5, 10));
        assert!(r.removed.is_empty() && r.trimmed.is_empty());

        // Out of range or not DNA: nothing is written at all.
        let keep = p.seq.clone();
        assert!(p.substitute(&[(0, b'G'), (20, b'A')]).is_err());
        assert!(p.substitute(&[(0, b'G'), (1, b'Z')]).is_err());
        assert_eq!(p.seq, keep);
        assert_eq!(p.substitute(&[]).unwrap().inserted, (0, 0));
    }

    #[test]
    fn rejects_bad_input() {
        let mut p = plasmid();
        assert!(p.insert(3, b"ACGZ").is_err());
        assert!(p.delete(0, 25).is_err());
        let mut lin = plasmid();
        lin.circular = false;
        lin.features.pop();
        assert!(lin.delete(18, 2).is_err());
        assert!(lin.insert(20, b"AC").is_ok()); // append
        assert_eq!(lin.len(), 22);
    }

    #[test]
    fn cds_survives_codon_change_in_real_plasmid() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let mut p = Plasmid::parse(data, "x").unwrap();
        let tet = p.features.iter().position(|f| f.label == "tet" && f.kind == "CDS").unwrap();
        let before = p.feature_seq(&p.features[tet]).len();
        let s = p.features[tet].start + 30;
        p.replace(s, s + 3, b"GCT").unwrap();
        p.insert(10, b"GAATTC").unwrap(); // add an EcoRI site upstream
        let tet = p.features.iter().position(|f| f.label == "tet" && f.kind == "CDS").unwrap();
        let after = p.feature_seq(&p.features[tet]);
        assert_eq!(after.len(), before);
        assert_eq!(&after[..3], b"ATG");
        assert_eq!(&after[30..33], b"GCT");
        assert_eq!(p.len(), 4367);
    }
}
