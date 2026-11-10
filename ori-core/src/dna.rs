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
}
