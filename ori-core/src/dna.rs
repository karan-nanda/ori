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

/// A short, stable digest of some bytes: FNV-1a, taken down to 32 bits.
///
/// Not a security hash and not trying to be. It has one job — being the same
/// number on every machine, in every version, for the same input — so that
/// two copies of a thing can be told apart, and so a written record can name
/// the exact sequence it was about. Anything that has to survive being
/// written down and compared later uses this.
pub fn fingerprint(bytes: &[u8]) -> u32 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in bytes {
        h ^= *b as u64;
        h = h.wrapping_mul(0x1000_0000_01b3);
    }
    h as u32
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

/// The codon at index `i` of [`CODON_TABLE`]: the inverse of the index that
/// [`translate_codon`] computes.
fn codon_at(i: usize) -> [u8; 3] {
    const B: &[u8; 4] = b"TCAG"; // the order codon_index assigns
    [B[i >> 4], B[(i >> 2) & 3], B[i & 3]]
}

/// Every codon for the same amino acid, including `codon` itself.
///
/// Empty for a codon with an ambiguous base, which doesn't encode one amino
/// acid and so has no synonyms to offer.
pub fn synonyms(codon: &[u8]) -> Vec<[u8; 3]> {
    let aa = translate_codon(codon);
    if aa == b'X' {
        return vec![];
    }
    (0..64).filter(|&i| CODON_TABLE[i] == aa).map(codon_at).collect()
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

/// An organism whose codon preferences Ori can rank synonyms by.
///
/// Swapping a codon for a synonym is silent in the protein but not in the
/// cell: a codon the host rarely reads is translated slowly, and the choice
/// genuinely differs between hosts. *E. coli* reads Leu's CTG at 52.6 per
/// thousand and CTA at 3.9; *S. cerevisiae* reads them at 10.5 and 13.4, so
/// the codon *E. coli* avoids is the one yeast mildly prefers. Picking the
/// wrong host doesn't fail loudly — it quietly tunes the construct for a cell
/// it isn't going into.
///
/// Every table is the Kazusa codon usage database's count over GenBank CDSs.
/// `codons` is how many codons each was counted from, and it is carried here
/// rather than dropped because the tables differ by three orders of magnitude:
/// a table from 38,000 codons is a far weaker claim than one from 40 million,
/// and that is worth showing someone before they act on a ranking.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Host {
    /// What a biologist would call it on a bench: "E. coli", "CHO".
    pub name: &'static str,
    /// The organism the codons were actually counted in.
    pub latin: &'static str,
    /// Codons the table was counted from: its weight of evidence.
    pub codons: u32,
    usage: &'static [f64; 64],
}

/// The hosts Ori knows, cloning strain first. See [`Host`] for where the
/// numbers come from and `tools/codon_check.py` for re-checking them.
pub static HOSTS: &[Host] = &[
    Host { name: "E. coli", latin: "Escherichia coli K-12", codons: 1_363_228, usage: ECOLI },
    Host { name: "Yeast", latin: "Saccharomyces cerevisiae", codons: 6_534_504, usage: YEAST },
    Host { name: "Pichia", latin: "Komagataella phaffii (Pichia pastoris)", codons: 81_301, usage: PICHIA },
    Host { name: "B. subtilis", latin: "Bacillus subtilis", codons: 815_445, usage: BSUBTILIS },
    Host { name: "Human", latin: "Homo sapiens", codons: 40_662_582, usage: HUMAN },
    Host { name: "CHO", latin: "Cricetulus griseus", codons: 153_527, usage: CHO },
    Host { name: "Insect (Sf9)", latin: "Spodoptera frugiperda", codons: 38_777, usage: SF9 },
    Host { name: "Arabidopsis", latin: "Arabidopsis thaliana", codons: 31_098_475, usage: ARABIDOPSIS },
];

impl Host {
    /// The default wherever a host hasn't been chosen. Ori's samples are
    /// *E. coli* plasmids and its assembly chemistry is cloning-strain
    /// chemistry, so this is the one to be wrong about least often.
    pub fn ecoli() -> &'static Host {
        &HOSTS[0]
    }

    /// Is this host a bacterium?
    ///
    /// Two things hang off it, both with evidence in the sample files:
    /// which codons translation can begin at (`rop` on pBR322 and `lacIq` on
    /// pGEX-4T-1 both begin GTG), and whether a Shine-Dalgarno spacing or a
    /// Kozak context is the thing worth measuring. Matched by name rather
    /// than stored as a field because [`HOSTS`] is eight entries long and a
    /// ninth would have to be added here anyway to mean anything.
    pub fn prokaryote(&self) -> bool {
        matches!(self.name, "E. coli" | "B. subtilis")
    }

    pub fn by_name(name: &str) -> Option<&'static Host> {
        HOSTS.iter().find(|h| h.name.eq_ignore_ascii_case(name))
    }

    /// How often this host uses `codon`, per thousand codons; 0 if the codon
    /// has an ambiguous base.
    pub fn codon_usage(&self, codon: &[u8]) -> f64 {
        match (codon_index(codon[0]), codon_index(codon[1]), codon_index(codon[2])) {
            (Some(a), Some(b), Some(d)) => self.usage[a << 4 | b << 2 | d],
            _ => 0.0,
        }
    }

    /// `codon`'s usage as a fraction of this host's favourite codon for the
    /// same amino acid: 1.0 for the one it prefers, towards 0 for one it
    /// avoids.
    ///
    /// Raw usage can't be compared between amino acids — Leu's CTG beats every
    /// Gly codon in *E. coli* simply because Leu is commoner — so this is the
    /// honest comparison when choosing which synonym to swap in.
    pub fn relative_codon_usage(&self, codon: &[u8]) -> f64 {
        let aa = translate_codon(codon);
        if aa == b'X' {
            return 0.0;
        }
        let best =
            (0..64).filter(|&i| CODON_TABLE[i] == aa).fold(0.0f64, |m, i| m.max(self.usage[i]));
        if best > 0.0 { self.codon_usage(codon) / best } else { 0.0 }
    }
}

/// *Escherichia coli* K-12, 4,290 CDSs. The W3110 table (4,332 CDSs) agrees
/// with this everywhere to within 0.5 per thousand.
const ECOLI: &[f64; 64] = &[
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

/// *Saccharomyces cerevisiae*, 14,411 CDSs.
const YEAST: &[f64; 64] = &[
    // TTT  TTC  TTA  TTG  TCT  TCC  TCA  TCG  TAT  TAC  TAA  TAG  TGT  TGC  TGA  TGG
    26.1, 18.4, 26.2, 27.2, 23.5, 14.2, 18.7, 8.6, 18.8, 14.8, 1.1, 0.5, 8.1, 4.8, 0.7, 10.4,
    // CTT  CTC  CTA  CTG  CCT  CCC  CCA  CCG  CAT  CAC  CAA  CAG  CGT  CGC  CGA  CGG
    12.3, 5.4, 13.4, 10.5, 13.5, 6.8, 18.3, 5.3, 13.6, 7.8, 27.3, 12.1, 6.4, 2.6, 3.0, 1.7,
    // ATT  ATC  ATA  ATG  ACT  ACC  ACA  ACG  AAT  AAC  AAA  AAG  AGT  AGC  AGA  AGG
    30.1, 17.2, 17.8, 20.9, 20.3, 12.7, 17.8, 8.0, 35.7, 24.8, 41.9, 30.8, 14.2, 9.8, 21.3, 9.2,
    // GTT  GTC  GTA  GTG  GCT  GCC  GCA  GCG  GAT  GAC  GAA  GAG  GGT  GGC  GGA  GGG
    22.1, 11.8, 11.8, 10.8, 21.2, 12.6, 16.2, 6.2, 37.6, 20.2, 45.6, 19.2, 23.9, 9.8, 10.9, 6.0,
];

/// *Komagataella phaffii* (*Pichia pastoris*), 137 CDSs.
const PICHIA: &[f64; 64] = &[
    // TTT  TTC  TTA  TTG  TCT  TCC  TCA  TCG  TAT  TAC  TAA  TAG  TGT  TGC  TGA  TGG
    24.1, 20.6, 15.6, 31.5, 24.4, 16.5, 15.2, 7.4, 16.0, 18.1, 0.8, 0.5, 7.7, 4.4, 0.3, 10.3,
    // CTT  CTC  CTA  CTG  CCT  CCC  CCA  CCG  CAT  CAC  CAA  CAG  CGT  CGC  CGA  CGG
    15.9, 7.6, 10.7, 14.9, 15.8, 6.8, 18.9, 3.9, 11.8, 9.1, 25.4, 16.3, 6.9, 2.2, 4.2, 1.9,
    // ATT  ATC  ATA  ATG  ACT  ACC  ACA  ACG  AAT  AAC  AAA  AAG  AGT  AGC  AGA  AGG
    31.1, 19.4, 11.1, 18.7, 22.4, 14.5, 13.8, 6.0, 25.1, 26.7, 29.9, 33.8, 12.5, 7.6, 20.1, 6.6,
    // GTT  GTC  GTA  GTG  GCT  GCC  GCA  GCG  GAT  GAC  GAA  GAG  GGT  GGC  GGA  GGG
    26.9, 14.9, 9.9, 12.3, 28.9, 16.6, 15.1, 3.9, 35.7, 25.9, 37.4, 29.0, 25.5, 8.1, 19.1, 5.8,
];

/// *Bacillus subtilis*, 2,529 CDSs.
const BSUBTILIS: &[f64; 64] = &[
    // TTT  TTC  TTA  TTG  TCT  TCC  TCA  TCG  TAT  TAC  TAA  TAG  TGT  TGC  TGA  TGG
    30.0, 14.3, 19.8, 15.8, 12.7, 8.3, 14.6, 6.5, 23.3, 12.6, 1.9, 0.5, 3.6, 4.3, 0.8, 10.7,
    // CTT  CTC  CTA  CTG  CCT  CCC  CCA  CCG  CAT  CAC  CAA  CAG  CGT  CGC  CGA  CGG
    21.8, 10.7, 4.9, 23.0, 10.6, 3.5, 7.1, 16.3, 15.7, 7.5, 20.4, 18.5, 7.2, 8.2, 4.3, 6.9,
    // ATT  ATC  ATA  ATG  ACT  ACC  ACA  ACG  AAT  AAC  AAA  AAG  AGT  AGC  AGA  AGG
    36.2, 27.2, 9.8, 26.3, 8.7, 9.0, 21.6, 14.9, 22.9, 17.8, 48.4, 20.8, 6.8, 14.4, 10.5, 4.1,
    // GTT  GTC  GTA  GTG  GCT  GCC  GCA  GCG  GAT  GAC  GAA  GAG  GGT  GGC  GGA  GGG
    18.6, 17.3, 13.0, 17.3, 18.6, 16.5, 21.1, 19.8, 33.2, 19.0, 48.1, 22.6, 13.0, 23.3, 21.8, 11.2,
];

/// *Homo sapiens*, 93,487 CDSs.
const HUMAN: &[f64; 64] = &[
    // TTT  TTC  TTA  TTG  TCT  TCC  TCA  TCG  TAT  TAC  TAA  TAG  TGT  TGC  TGA  TGG
    17.6, 20.3, 7.7, 12.9, 15.2, 17.7, 12.2, 4.4, 12.2, 15.3, 1.0, 0.8, 10.6, 12.6, 1.6, 13.2,
    // CTT  CTC  CTA  CTG  CCT  CCC  CCA  CCG  CAT  CAC  CAA  CAG  CGT  CGC  CGA  CGG
    13.2, 19.6, 7.2, 39.6, 17.5, 19.8, 16.9, 6.9, 10.9, 15.1, 12.3, 34.2, 4.5, 10.4, 6.2, 11.4,
    // ATT  ATC  ATA  ATG  ACT  ACC  ACA  ACG  AAT  AAC  AAA  AAG  AGT  AGC  AGA  AGG
    16.0, 20.8, 7.5, 22.0, 13.1, 18.9, 15.1, 6.1, 17.0, 19.1, 24.4, 31.9, 12.1, 19.5, 12.2, 12.0,
    // GTT  GTC  GTA  GTG  GCT  GCC  GCA  GCG  GAT  GAC  GAA  GAG  GGT  GGC  GGA  GGG
    11.0, 14.5, 7.1, 28.1, 18.4, 27.7, 15.8, 7.4, 21.8, 25.1, 29.0, 39.6, 10.8, 22.2, 16.5, 16.5,
];

/// *Cricetulus griseus* (the CHO line's species), 331 CDSs.
const CHO: &[f64; 64] = &[
    // TTT  TTC  TTA  TTG  TCT  TCC  TCA  TCG  TAT  TAC  TAA  TAG  TGT  TGC  TGA  TGG
    19.6, 22.0, 6.4, 14.1, 16.0, 16.5, 10.3, 3.4, 13.1, 16.4, 0.6, 0.5, 9.1, 10.3, 1.2, 13.1,
    // CTT  CTC  CTA  CTG  CCT  CCC  CCA  CCG  CAT  CAC  CAA  CAG  CGT  CGC  CGA  CGG
    13.2, 18.4, 7.6, 38.8, 16.7, 17.0, 15.6, 4.3, 10.2, 12.9, 10.3, 33.4, 5.6, 9.3, 7.2, 10.1,
    // ATT  ATC  ATA  ATG  ACT  ACC  ACA  ACG  AAT  AAC  AAA  AAG  AGT  AGC  AGA  AGG
    17.4, 24.8, 6.9, 23.0, 14.1, 20.3, 15.7, 4.5, 17.4, 21.2, 24.6, 38.4, 11.4, 16.4, 10.1, 10.2,
    // GTT  GTC  GTA  GTG  GCT  GCC  GCA  GCG  GAT  GAC  GAA  GAG  GGT  GGC  GGA  GGG
    11.6, 15.7, 7.8, 30.1, 22.4, 25.9, 16.3, 5.0, 24.6, 28.1, 28.4, 41.1, 12.8, 21.3, 15.8, 13.4,
];

/// *Spodoptera frugiperda* (Sf9 and Sf21 come from it), 142 CDSs.
const SF9: &[f64; 64] = &[
    // TTT  TTC  TTA  TTG  TCT  TCC  TCA  TCG  TAT  TAC  TAA  TAG  TGT  TGC  TGA  TGG
    10.1, 27.5, 7.7, 15.9, 10.7, 12.6, 10.6, 7.7, 10.0, 24.4, 2.3, 0.7, 8.5, 13.2, 0.7, 13.3,
    // CTT  CTC  CTA  CTG  CCT  CCC  CCA  CCG  CAT  CAC  CAA  CAG  CGT  CGC  CGA  CGG
    9.6, 17.0, 7.0, 24.1, 14.1, 13.7, 13.6, 7.8, 8.7, 15.6, 16.1, 21.6, 15.3, 15.6, 5.4, 3.7,
    // ATT  ATC  ATA  ATG  ACT  ACC  ACA  ACG  AAT  AAC  AAA  AAG  AGT  AGC  AGA  AGG
    15.5, 28.3, 8.3, 27.0, 14.3, 17.2, 12.3, 9.4, 13.4, 28.8, 26.8, 49.2, 8.4, 11.1, 12.1, 12.6,
    // GTT  GTC  GTA  GTG  GCT  GCC  GCA  GCG  GAT  GAC  GAA  GAG  GGT  GGC  GGA  GGG
    14.1, 20.1, 12.0, 24.1, 24.6, 20.8, 12.8, 12.4, 21.9, 33.4, 27.6, 33.1, 21.5, 19.6, 17.8, 4.6,
];

/// *Arabidopsis thaliana*, 80,395 CDSs.
const ARABIDOPSIS: &[f64; 64] = &[
    // TTT  TTC  TTA  TTG  TCT  TCC  TCA  TCG  TAT  TAC  TAA  TAG  TGT  TGC  TGA  TGG
    21.8, 20.7, 12.7, 20.9, 25.2, 11.2, 18.3, 9.3, 14.6, 13.7, 0.9, 0.5, 10.5, 7.2, 1.2, 12.5,
    // CTT  CTC  CTA  CTG  CCT  CCC  CCA  CCG  CAT  CAC  CAA  CAG  CGT  CGC  CGA  CGG
    24.1, 16.1, 9.9, 9.8, 18.7, 5.3, 16.1, 8.6, 13.8, 8.7, 19.4, 15.2, 9.0, 3.8, 6.3, 4.9,
    // ATT  ATC  ATA  ATG  ACT  ACC  ACA  ACG  AAT  AAC  AAA  AAG  AGT  AGC  AGA  AGG
    21.5, 18.5, 12.6, 24.5, 17.5, 10.3, 15.7, 7.7, 22.3, 20.9, 30.8, 32.7, 14.0, 11.3, 19.0, 11.0,
    // GTT  GTC  GTA  GTG  GCT  GCC  GCA  GCG  GAT  GAC  GAA  GAG  GGT  GGC  GGA  GGG
    27.2, 12.8, 9.9, 17.4, 28.3, 10.3, 17.5, 9.0, 36.6, 17.2, 34.3, 32.2, 22.2, 9.2, 24.2, 10.2,
];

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
    fn synonymous_codons() {
        // The index inverts: every codon maps back to itself.
        for (i, &aa) in CODON_TABLE.iter().enumerate() {
            assert_eq!(translate_codon(&codon_at(i)), aa);
        }
        assert_eq!(codon_at(0), *b"TTT");

        // Met and Trp have one codon each; Leu, Ser and Arg have six.
        assert_eq!(synonyms(b"ATG"), vec![*b"ATG"]);
        assert_eq!(synonyms(b"TGG"), vec![*b"TGG"]);
        for six in [&b"CTG"[..], b"TCT", b"CGC"] {
            assert_eq!(synonyms(six).len(), 6, "{six:?}");
        }
        // Stops are synonyms of each other, and there are three.
        assert_eq!(synonyms(b"TAA").len(), 3);

        // Every synonym encodes the same amino acid, and the set contains the
        // codon it was asked about.
        for i in 0..64 {
            let c = codon_at(i);
            let syn = synonyms(&c);
            assert!(syn.contains(&c), "{c:?}");
            assert!(syn.iter().all(|s| translate_codon(s) == translate_codon(&c)), "{c:?}");
        }
        assert!(synonyms(b"NNN").is_empty());
    }

    #[test]
    fn every_host_table_is_a_whole_per_thousand_table() {
        for h in HOSTS {
            // The 64 frequencies are per thousand codons, so they come to
            // 1000. Rounding each to one decimal can move the total by a few,
            // nothing more — this is the check that catches a slip in
            // transcribing 64 numbers off a web page, which is how all eight
            // of these got here.
            let sum: f64 = (0..64).map(|i| h.usage[i]).sum();
            assert!((sum - 1000.0).abs() < 6.0, "{} sums to {sum}", h.name);
            assert!((0..64).all(|i| h.usage[i] > 0.0), "{} has an unused codon", h.name);
            // Every amino acid needs a codon with weight, or ranking synonyms
            // for it would divide by zero.
            for aa in AMINO_ACIDS {
                let best = (0..64)
                    .filter(|&i| CODON_TABLE[i] == *aa)
                    .fold(0.0f64, |m, i| m.max(h.usage[i]));
                assert!(best > 0.0, "{} has no codon for {}", h.name, *aa as char);
            }
            assert_eq!(Host::by_name(h.name), Some(h));
        }
        assert_eq!(Host::ecoli().name, "E. coli");
        assert!(Host::by_name("Nessie").is_none());
    }

    #[test]
    fn codon_usage_table() {
        let ec = Host::ecoli();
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
            assert!(ec.codon_usage(common) > ec.codon_usage(rare), "{common:?} should beat {rare:?}");
        }
        assert_eq!(ec.codon_usage(b"NNN"), 0.0);
    }

    #[test]
    fn relative_usage_is_per_amino_acid() {
        let ec = Host::ecoli();
        // The preferred codon of each amino acid scores 1.
        for best in [&b"CTG"[..], b"GGC", b"CGC", b"AAA", b"GAA", b"ATT", b"GCG"] {
            assert_eq!(ec.relative_codon_usage(best), 1.0, "{best:?}");
        }
        // Raw usage would rank a mediocre Leu codon above the best Gly codon;
        // relative usage doesn't.
        assert!(ec.codon_usage(b"CTT") < ec.codon_usage(b"GGC"));
        assert!(ec.relative_codon_usage(b"GGC") > ec.relative_codon_usage(b"CTT"));
        assert!(ec.relative_codon_usage(b"CGA") < 0.2); // Arg CGA really is avoided
        assert_eq!(ec.relative_codon_usage(b"NNN"), 0.0);
    }

    #[test]
    fn the_hosts_actually_disagree() {
        let (ec, yeast) = (Host::ecoli(), Host::by_name("Yeast").unwrap());
        // The case the whole feature exists for: E. coli's favourite Leu codon
        // is one of yeast's least used, and vice versa. Pick the wrong host
        // and domestication swaps in a codon the cell reads slowly.
        assert_eq!(ec.relative_codon_usage(b"CTG"), 1.0);
        assert!(ec.relative_codon_usage(b"TTG") < 0.3);
        assert_eq!(yeast.relative_codon_usage(b"TTG"), 1.0);
        assert!(yeast.relative_codon_usage(b"CTG") < 0.4);
        // Arg is the other classic: E. coli reads CGT/CGC, yeast reads AGA.
        assert_eq!(ec.relative_codon_usage(b"CGC"), 1.0);
        assert_eq!(yeast.relative_codon_usage(b"AGA"), 1.0);
        // So the preferred synonym really does differ between hosts, which is
        // the only reason to carry eight tables rather than one.
        let differing = [b"CTG", b"CGC", b"GGC", b"CCG"]
            .iter()
            .filter(|c| ec.relative_codon_usage(**c) != yeast.relative_codon_usage(**c))
            .count();
        assert_eq!(differing, 4);
    }
}
