//! Basic DNA operations: complement, IUPAC matching, translation, GC.

pub fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'G' => b'C',
        b'C' => b'G',
        // IUPAC ambiguity codes complement too.
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        b'S' | b'W' | b'N' => b,
        other => other,
    }
}

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement(b)).collect()
}

/// Bitmask of the bases an IUPAC code stands for (A=1, C=2, G=4, T=8).
const fn iupac_mask(b: u8) -> u8 {
    match b {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 1 | 4,
        b'Y' => 2 | 8,
        b'S' => 2 | 4,
        b'W' => 1 | 8,
        b'K' => 4 | 8,
        b'M' => 1 | 2,
        b'B' => 2 | 4 | 8,
        b'D' => 1 | 4 | 8,
        b'H' => 1 | 2 | 8,
        b'V' => 1 | 2 | 4,
        b'N' => 15,
        _ => 0,
    }
}

/// Does a concrete base match an IUPAC pattern symbol?
#[inline]
pub fn iupac_matches(pattern: u8, base: u8) -> bool {
    let b = iupac_mask(base);
    // A concrete base has exactly one bit set; ambiguous template bases never match.
    b.count_ones() == 1 && iupac_mask(pattern) & b != 0
}

/// Uppercase and keep only letters (drops digits, whitespace from pasted text).
pub fn clean(seq: &[u8]) -> Vec<u8> {
    seq.iter().filter(|b| b.is_ascii_alphabetic()).map(|b| b.to_ascii_uppercase()).collect()
}

pub fn gc_fraction(seq: &[u8]) -> f64 {
    if seq.is_empty() {
        return 0.0;
    }
    let gc = seq.iter().filter(|&&b| matches!(b, b'G' | b'C' | b'S')).count();
    gc as f64 / seq.len() as f64
}

/// Standard genetic code (NCBI table 1), indexed by (b1<<4 | b2<<2 | b3) with T=0,C=1,A=2,G=3.
const CODON_TABLE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

fn codon_index(b: u8) -> Option<usize> {
    match b {
        b'T' | b'U' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

/// Translate one codon; 'X' for codons with ambiguous bases.
pub fn translate_codon(c: &[u8]) -> u8 {
    match (codon_index(c[0]), codon_index(c[1]), codon_index(c[2])) {
        (Some(a), Some(b), Some(d)) => CODON_TABLE[a << 4 | b << 2 | d],
        _ => b'X',
    }
}

pub fn translate(seq: &[u8]) -> String {
    seq.as_chunks::<3>().0.iter().map(|c| translate_codon(c) as char).collect()
}

/// The 20 standard amino acids, in the order a protein language model's
/// probability vector uses. `ori-app/assets/esm.js` emits them in this order,
/// and [`crate::domesticate::Residue`] indexes by it; change them together.
pub const AMINO_ACIDS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// Position of an amino acid in [`AMINO_ACIDS`]. None for anything that isn't
/// one of the twenty — a stop codon, or the X an ambiguous codon translates to.
pub fn aa_index(aa: u8) -> Option<usize> {
    AMINO_ACIDS.iter().position(|&a| a == aa.to_ascii_uppercase())
}

/// Codon usage in *E. coli* K-12, occurrences per thousand codons (Kazusa),
/// indexed like `CODON_TABLE`. Used only to rank synonymous codons against
/// each other, so the absolute scale doesn't matter: swapping in CTA for CTG
/// is silent but slows translation, and this is what tells the two apart.
const CODON_USAGE: &[f64; 64] = &[
    // TTT  TTC  TTA  TTG   TCT  TCC  TCA  TCG   TAT  TAC  TAA  TAG   TGT  TGC  TGA  TGG
    22.1, 16.6, 13.9, 13.7, 8.5, 8.6, 7.2, 8.9, 16.2, 12.2, 2.0, 0.2, 5.2, 6.4, 0.9, 15.3,
    // CTT  CTC  CTA  CTG   CCT  CCC  CCA  CCG   CAT  CAC  CAA  CAG   CGT  CGC  CGA  CGG
    11.0, 11.0, 3.9, 52.6, 7.0, 5.5, 8.4, 23.2, 12.9, 9.6, 15.3, 28.8, 20.9, 22.0, 3.6, 5.4,
    // ATT  ATC  ATA  ATG   ACT  ACC  ACA  ACG   AAT  AAC  AAA  AAG   AGT  AGC  AGA  AGG
    30.3, 25.1, 4.4, 27.9, 9.0, 23.4, 7.1, 14.4, 17.7, 21.6, 33.6, 10.3, 8.8, 16.1, 2.1, 1.2,
    // GTT  GTC  GTA  GTG   GCT  GCC  GCA  GCG   GAT  GAC  GAA  GAG   GGT  GGC  GGA  GGG
    18.3, 15.3, 10.9, 26.4, 15.4, 25.5, 20.2, 33.6, 32.1, 19.1, 39.4, 17.8, 24.7, 29.6, 8.0,
    11.1,
];

/// How often `codon` is used in *E. coli*, per thousand codons; 0 if the codon
/// has an ambiguous base.
pub fn codon_usage(codon: &[u8]) -> f64 {
    match (codon_index(codon[0]), codon_index(codon[1]), codon_index(codon[2])) {
        (Some(a), Some(b), Some(d)) => CODON_USAGE[a << 4 | b << 2 | d],
        _ => 0.0,
    }
}

/// `codon`'s usage as a fraction of the most-used codon for the same amino
/// acid: 1.0 for the one *E. coli* prefers, down towards 0 for one it avoids.
/// Raw usage can't be compared between amino acids — Leu's CTG beats every Gly
/// codon simply because Leu is commoner — so this is the honest comparison
/// when choosing which synonym to swap in.
pub fn relative_codon_usage(codon: &[u8]) -> f64 {
    let aa = translate_codon(codon);
    if aa == b'X' {
        return 0.0;
    }
    let best = (0..64).filter(|&i| CODON_TABLE[i] == aa).fold(0.0f64, |m, i| m.max(CODON_USAGE[i]));
    if best > 0.0 { codon_usage(codon) / best } else { 0.0 }
}

pub fn is_stop(c: &[u8]) -> bool {
    translate_codon(c) == b'*'
}

pub fn is_start(c: &[u8]) -> bool {
    c == b"ATG"
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp_basic() {
        assert_eq!(revcomp(b"GAATTC"), b"GAATTC");
        assert_eq!(revcomp(b"AACG"), b"CGTT");
        assert_eq!(revcomp(b"GGTCTC"), b"GAGACC");
    }

    #[test]
    fn iupac() {
        assert!(iupac_matches(b'N', b'A'));
        assert!(iupac_matches(b'R', b'G'));
        assert!(!iupac_matches(b'R', b'C'));
        assert!(!iupac_matches(b'A', b'N'));
    }

    #[test]
    fn translation() {
        assert_eq!(translate(b"ATGGCCTAA"), "MA*");
        assert_eq!(translate(b"TTTTGG"), "FW");
        assert_eq!(translate(b"ATGNNN"), "MX");
        // Every codon maps to something; exactly 3 stops in the standard code.
        assert_eq!(CODON_TABLE.iter().filter(|&&c| c == b'*').count(), 3);
    }

    #[test]
    fn codon_usage_table() {
        // It's a per-thousand table, so it sums to 1000.
        let sum: f64 = CODON_USAGE.iter().sum();
        assert!((sum - 1000.0).abs() < 5.0, "sums to {sum}");
        assert!(CODON_USAGE.iter().all(|&v| v > 0.0));
        // The textbook E. coli preferences, which are what the ranking relies on.
        for (common, rare) in [
            (&b"CTG"[..], &b"CTA"[..]), // Leu
            (b"CGT", b"AGG"),           // Arg
            (b"GGC", b"GGA"),           // Gly
            (b"AAA", b"AAG"),           // Lys
            (b"GAA", b"GAG"),           // Glu
            (b"CCG", b"CCC"),           // Pro
            (b"ATC", b"ATA"),           // Ile
        ] {
            assert_eq!(translate(common), translate(rare), "{common:?} / {rare:?} aren't synonyms");
            assert!(codon_usage(common) > codon_usage(rare), "{common:?} should beat {rare:?}");
        }
        assert_eq!(codon_usage(b"NNN"), 0.0);
    }

    #[test]
    fn relative_usage_is_per_amino_acid() {
        // The preferred codon of each amino acid scores 1.
        for best in [&b"CTG"[..], b"GGC", b"CGC", b"AAA", b"GAA", b"ATT", b"GCG"] {
            assert_eq!(relative_codon_usage(best), 1.0, "{best:?}");
        }
        // Raw usage would rank a mediocre Leu codon above the best Gly codon;
        // relative usage doesn't.
        assert!(codon_usage(b"CTT") < codon_usage(b"GGC"));
        assert!(relative_codon_usage(b"GGC") > relative_codon_usage(b"CTT"));
        assert!(relative_codon_usage(b"CGA") < 0.2); // Arg CGA really is avoided
        assert_eq!(relative_codon_usage(b"NNN"), 0.0);
    }
}
