//! Virtual restriction digests and agarose gel simulation.

use crate::enzymes::{Enzyme, find_sites};
use crate::plasmid::{Plasmid, region_len};

#[derive(Debug, Clone, PartialEq)]
pub struct Fragment {
    /// Top-strand cut position at each end (half-open, may wrap).
    pub start: usize,
    pub end: usize,
    pub len: usize,
    pub left: Option<&'static str>,
    pub right: Option<&'static str>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Digest {
    /// Sorted largest first, as you'd read a gel top-down.
    pub fragments: Vec<Fragment>,
    /// Circular DNA with no cut: runs as supercoiled, not at its true size.
    pub uncut_circular: bool,
}

pub fn digest(p: &Plasmid, enzymes: &[&'static Enzyme]) -> Digest {
    let n = p.len();
    let mut cuts: Vec<(usize, &'static str)> = enzymes
        .iter()
        .flat_map(|e| find_sites(&p.seq, p.circular, e).into_iter().map(|s| (s.cut, s.enzyme.name)))
        .collect();
    cuts.sort();
    cuts.dedup_by_key(|c| c.0); // two enzymes cutting at the same spot = one cut

    let mut fragments = Vec::new();
    if p.circular {
        if cuts.is_empty() {
            return Digest {
                fragments: vec![Fragment { start: 0, end: n, len: n, left: None, right: None }],
                uncut_circular: true,
            };
        }
        for i in 0..cuts.len() {
            let (a, ea) = cuts[i];
            let (b, eb) = cuts[(i + 1) % cuts.len()];
            let len = if cuts.len() == 1 { n } else { region_len(n, true, a, b) };
            fragments.push(Fragment { start: a, end: b, len, left: Some(ea), right: Some(eb) });
        }
    } else {
        let mut prev: (usize, Option<&'static str>) = (0, None);
        for &(c, e) in cuts.iter().filter(|c| c.0 > 0 && c.0 < n) {
            fragments.push(Fragment { start: prev.0, end: c, len: c - prev.0, left: prev.1, right: Some(e) });
            prev = (c, Some(e));
        }
        fragments.push(Fragment { start: prev.0, end: n, len: n - prev.0, left: prev.1, right: None });
    }
    fragments.sort_by(|a, b| b.len.cmp(&a.len).then(a.start.cmp(&b.start)));
    Digest { fragments, uncut_circular: false }
}

/// NEB 1 kb DNA Ladder (N3232) band sizes.
pub const LADDER_1KB: &[usize] = &[10_000, 8_000, 6_000, 5_000, 4_000, 3_000, 2_000, 1_500, 1_000, 500];

/// Relative migration distance (0 = well, 1 = bottom of gel) for a linear
/// fragment. Over the useful range of a ~1% gel, distance is close to
/// linear in log10(size), which is what this models.
pub fn migration(bp: usize) -> f64 {
    const MIN_BP: f64 = 250.0;
    const MAX_BP: f64 = 20_000.0;
    let x = (bp as f64).clamp(MIN_BP, MAX_BP).log10();
    (MAX_BP.log10() - x) / (MAX_BP.log10() - MIN_BP.log10())
}

/// Supercoiled plasmid DNA is compact and runs ahead of its linear size,
/// very roughly like a linear fragment ~70% as long. Real behaviour depends
/// on the gel, buffer and stain, so the UI labels this as approximate.
pub fn migration_supercoiled(bp: usize) -> f64 {
    migration((bp as f64 * 0.7) as usize)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn puc19() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap()
    }
    fn enz(n: &str) -> &'static Enzyme {
        Enzyme::by_name(n).unwrap()
    }

    #[test]
    fn single_cut_linearises() {
        let d = digest(&puc19(), &[enz("EcoRI")]);
        assert_eq!(d.fragments.len(), 1);
        assert_eq!(d.fragments[0].len, 2686);
        assert!(!d.uncut_circular);
    }

    #[test]
    fn uncut_and_fragment_sums() {
        let p = puc19();
        assert!(digest(&p, &[enz("NotI")]).uncut_circular);
        let d = digest(&p, &[enz("EcoRI"), enz("HindIII")]);
        assert_eq!(d.fragments.len(), 2);
        assert_eq!(d.fragments.iter().map(|f| f.len).sum::<usize>(), 2686);
        // EcoRI and HindIII flank the pUC19 MCS: one ~51 bp drop-out plus the backbone.
        assert!(d.fragments[1].len < 60, "{:?}", d.fragments);
    }

    #[test]
    fn linear_fragments() {
        let p = Plasmid {
            name: "lin".into(),
            description: String::new(),
            seq: b"AAAAGAATTCAAAAAAAAAAGAATTCAAA".to_vec(),
            circular: false,
            features: vec![],
        };
        let d = digest(&p, &[enz("EcoRI")]);
        let mut lens: Vec<_> = d.fragments.iter().map(|f| f.len).collect();
        lens.sort();
        // GAATTC at 4 and 20; EcoRI cuts after the G => cuts at 5 and 21.
        assert_eq!(lens, vec![5, 8, 16]);
    }

    #[test]
    fn gel_is_monotonic() {
        assert!(migration(500) > migration(1000));
        assert!(migration(1000) > migration(10_000));
        assert!((0.0..=1.0).contains(&migration(50)));
        assert!(migration_supercoiled(3000) > migration(3000));
    }
}
