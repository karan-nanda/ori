//! TA cloning: one base of overhang, and no enzyme on the insert at all.
//!
//! Taq polymerase has no 3′→5′ proofreading, and as a side effect it leaves
//! a single non-templated **A** on the 3′ end of each strand of its product.
//! A T-vector is supplied cut, with a single 3′ **T** waiting on each end.
//! A pairs with T, ligase closes it, and a PCR product goes straight into a
//! vector with no restriction site, no primer tail and no homology arm.
//!
//! It is the cheapest cloning there is, and the one with the most ways to be
//! disappointed. The three worth knowing before setting it up are all here,
//! and only one of them is arithmetic.
//!
//! # It is never directional, and that is not a warning, it is the method
//!
//! Both ends of the vector are a T and both ends of the insert are an A, so
//! the insert goes in **both ways round** and roughly half the colonies are
//! backwards. Nothing can be done about that at the bench, so the useful
//! thing is not to complain about it but to answer the question it creates:
//! *which digest tells the two apart?* That is [`crate::screen`]'s job
//! already, and [`Ta::how_to_tell`] hands it the two molecules.
//!
//! # A T-vector cannot close on itself, which is the one thing in its favour
//!
//! Its two ends are both a 3′ T, and T does not pair with T, so there is no
//! empty-vector background of the kind single-enzyme restriction cloning
//! gives. Ori does not need telling this — it falls out of
//! [`crate::ligate::Piece::self_closes`] now that ends are compared for
//! complementarity rather than equality. Under the old rule two T ends
//! compared equal and a T-vector was reported as re-closing, which is the
//! exact opposite of the truth.
//!
//! # The failure Ori cannot see
//!
//! **A proofreading polymerase leaves no A.** Pfu, Phusion, Q5 and the rest
//! give a blunt product, and blunt against a T-vector does not ligate: the
//! reaction simply gives nothing, with no clue as to why. Ori cannot tell
//! which enzyme made a sequence — nothing in the bases records it — so this
//! is stated as a condition of the method rather than guessed at or
//! quietly assumed. [`A_TAILING`] says what to do instead, because the fix
//! is twenty minutes with Taq and dATP rather than a redesign.

use crate::dna;
use crate::enzymes::Overhang;
use crate::ligate::{self, End, Ligation, Piece};
use crate::plasmid::{Feature, Plasmid, region_len};
use crate::screen;

/// What a non-proofreading polymerase leaves on the 3′ end of each strand.
pub const TAIL: u8 = b'A';
/// What the vector is supplied with, waiting for it.
pub const OVERHANG: u8 = b'T';

/// The fix when the product came off a proofreading polymerase.
pub const A_TAILING: &str =
    "a proofreading polymerase (Pfu, Phusion, Q5) leaves a blunt product with no A, and blunt \
     will not ligate into a T-vector — incubate it with Taq and dATP first, or use a blunt vector";

#[derive(Debug, Clone, PartialEq)]
pub struct TaError(pub String);

impl std::fmt::Display for TaError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for TaError {}

/// A PCR product as Taq leaves it: a 3′ A on each strand.
///
/// `seq` is the product as a sequence file has it — the duplex, without the
/// tails, because no file records them. The overhangs are added here, which
/// is the honest place for them: they are a property of the polymerase, not
/// of the sequence.
pub fn a_tailed(seq: &[u8], features: Vec<Feature>) -> Result<Piece, TaError> {
    let seq = dna::clean(seq);
    if seq.is_empty() {
        return Err(TaError("there is no insert to clone".into()));
    }
    Ok(overhung(&seq, TAIL, "Taq", features))
}

/// A T-vector: a linear molecule with a 3′ T on each strand.
///
/// A circular plasmid is opened at `at` first, since a T-vector is sold cut
/// and a file of one is usually still drawn as a circle.
pub fn t_vector(p: &Plasmid, at: usize) -> Result<Piece, TaError> {
    if p.len() < 2 {
        return Err(TaError(format!("{} is too short to be a vector", p.name)));
    }
    let at = if p.circular { at % p.len() } else { 0 };
    let seq = if p.circular { p.subseq(at, at) } else { p.seq.clone() };
    // The annotations, moved onto the opened molecule and clipped at the
    // join, the same way `Fragment::opened_at` does it.
    let n = p.len();
    let flen = seq.len();
    let features = p
        .features
        .iter()
        .filter_map(|f| {
            let rel = (f.start + n - at) % n;
            let len = region_len(n, p.circular, f.start, f.end);
            crate::assembly::clip(rel as i64, len, flen, n)
                .map(|(s, e)| Feature { start: s, end: e, ..f.clone() })
        })
        .collect();
    Ok(overhung(&seq, OVERHANG, "T-vector", features))
}

/// A duplex with a single 3′ `base` on each strand's 3′ end.
///
/// Both strands get one, and they are at opposite ends of the molecule —
/// each strand's own 3′ end — which is what makes both ends of the piece
/// look the same and the method non-directional.
fn overhung(seq: &[u8], base: u8, from: &'static str, features: Vec<Feature>) -> Piece {
    let top = [seq, &[base]].concat();
    let bottom = [dna::revcomp(seq).as_slice(), &[base]].concat();
    let end = || End { kind: Overhang::ThreePrime(1), seq: vec![base], enzyme: from };
    Piece {
        // Mirroring a feature onto the other strand reflects about this.
        // The two strands are the same length and offset by one base — each
        // overhangs the other's end by its own tail — so the far end of the
        // bottom strand sits one base short of the top's.
        shift: top.len() - 1,
        top,
        bottom,
        left: end(),
        right: end(),
        from: 0,
        features,
    }
}

/// A TA reaction: both ways the insert goes in, and what to do about it.
#[derive(Debug, Clone, PartialEq)]
pub struct Ta {
    /// Both orientations. TA always gives two, which is the point.
    pub products: Vec<Ligation>,
    /// True when the vector could come back with nothing in it.
    pub vector_recloses: bool,
    pub insert_len: usize,
}

impl Ta {
    /// The answer in a sentence.
    pub fn verdict(&self) -> String {
        let ways = match self.products.len() {
            0 => return "these ends will not ligate at all".into(),
            1 => "one way round only, which is not how TA behaves — check the ends",
            _ => "both ways round, so expect about half the colonies to be backwards",
        };
        format!(
            "{} bp goes in {}. The vector {} come back empty.",
            self.insert_len,
            ways,
            if self.vector_recloses { "can" } else { "cannot" }
        )
    }

    /// The two molecules, named, ready to be told apart or opened.
    pub fn as_plasmids(&self, name: &str, insert_label: &str) -> Vec<Plasmid> {
        self.products
            .iter()
            .map(|l| {
                let which = match l.orientation {
                    ligate::Orientation::Forward => "fwd",
                    ligate::Orientation::Reverse => "rev",
                };
                ligate::to_plasmid(l, &format!("{name}_{which}"), insert_label)
            })
            .collect()
    }

    /// Which digest distinguishes the two orientations.
    ///
    /// The question TA actually leaves you with, and it is
    /// [`crate::screen`]'s already — a gel that tells two constructs apart
    /// is the same problem whether they differ by an insert or by which way
    /// round it went. Reused rather than rewritten.
    pub fn how_to_tell(&self, name: &str, insert_label: &str) -> Option<screen::Screen> {
        let both = self.as_plasmids(name, insert_label);
        (both.len() == 2).then(|| screen::tell_apart(&both))
    }
}

/// Ligate an A-tailed insert into a T-vector.
pub fn clone_in(vector: &Piece, insert: &Piece) -> Result<Ta, TaError> {
    if !vector.could_exist() || !insert.could_exist() {
        return Err(TaError("one of these could not exist as a molecule".into()));
    }
    let products = ligate::insert_into(vector, insert);
    if products.is_empty() {
        return Err(TaError(format!(
            "the ends do not pair: the vector offers {} and the insert {}, and {A_TAILING}",
            show_end(&vector.right),
            show_end(&insert.left),
        )));
    }
    Ok(Ta {
        insert_len: insert.len().saturating_sub(1),
        vector_recloses: vector.self_closes(),
        products,
    })
}

fn show_end(e: &End) -> String {
    if e.seq.is_empty() {
        return "a blunt end".into();
    }
    format!("a 3′ {}", String::from_utf8_lossy(&e.seq))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pbr322() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "pBR322").unwrap()
    }

    fn filler(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(seed >> 33) as usize % 4]
            })
            .collect()
    }

    /// The whole method in one claim: an A goes into a T, both ways round.
    #[test]
    fn an_a_tailed_product_goes_into_a_t_vector_both_ways_round() {
        let v = t_vector(&pbr322(), 100).unwrap();
        let i = a_tailed(&filler(800, 1), vec![]).unwrap();
        let ta = clone_in(&v, &i).unwrap();

        assert_eq!(ta.products.len(), 2, "TA is never directional");
        let ways: Vec<_> = ta.products.iter().map(|p| p.orientation).collect();
        assert!(ways.contains(&ligate::Orientation::Forward));
        assert!(ways.contains(&ligate::Orientation::Reverse));

        // Both products are the same size, because they are the same two
        // molecules joined the other way up.
        assert_eq!(ta.products[0].len(), ta.products[1].len());
        // Vector + insert, plus the two base pairs the A:T joins make.
        assert_eq!(ta.products[0].len(), pbr322().len() + 800 + 2);
    }

    /// The one thing in TA's favour, and it must be derived rather than
    /// asserted: two 3′ T ends cannot pair with each other.
    #[test]
    fn a_t_vector_cannot_close_on_itself() {
        let v = t_vector(&pbr322(), 100).unwrap();
        assert!(!v.self_closes(), "T does not pair with T");
        let ta = clone_in(&v, &a_tailed(&filler(500, 2), vec![]).unwrap()).unwrap();
        assert!(!ta.vector_recloses);
        assert!(ta.verdict().contains("cannot come back empty"), "{}", ta.verdict());

        // And the contrast that makes the point: a vector cut with one
        // enzyme has two ends that *do* pair, so it does re-close.
        let cut = ligate::cut(&pbr322(), &[crate::enzymes::Enzyme::by_name("EcoRI").unwrap()]);
        assert!(cut[0].self_closes());
    }

    /// Blunt against a T-vector gives nothing, and the message has to say
    /// what to do rather than only that it failed.
    #[test]
    fn a_blunt_product_is_refused_and_told_how_to_fix_it() {
        let v = t_vector(&pbr322(), 100).unwrap();
        let blunt = Piece {
            top: filler(400, 3),
            bottom: dna::revcomp(&filler(400, 3)),
            left: End { kind: Overhang::Blunt, seq: vec![], enzyme: "Pfu" },
            right: End { kind: Overhang::Blunt, seq: vec![], enzyme: "Pfu" },
            from: 0,
            features: vec![],
            shift: 400,
        };
        let e = clone_in(&v, &blunt).unwrap_err();
        assert!(e.0.contains("blunt end"), "{}", e.0);
        assert!(e.0.contains("Taq and dATP"), "the message must name the fix: {}", e.0);
    }

    /// The vector's genes have to survive, or the product is a circle
    /// nobody can work with.
    #[test]
    fn the_vector_keeps_its_annotations_through_the_opening() {
        let v = t_vector(&pbr322(), 100).unwrap();
        assert!(
            v.features.iter().any(|f| f.label.contains("bla") || f.label.contains("Amp")),
            "opening the vector must not throw its genes away"
        );
        let ta = clone_in(&v, &a_tailed(&filler(600, 4), vec![]).unwrap()).unwrap();
        let p = &ta.as_plasmids("pTA", "insert")[0];
        assert!(p.features.iter().any(|f| f.label.contains("bla") || f.label.contains("Amp")));
        assert!(p.features.iter().any(|f| f.label == "insert"));
        assert!(p.circular);
    }

    /// An insert's own annotations have to come out the right way up, and
    /// the check is the bases under the feature rather than its numbers:
    /// a coordinate out by one looks entirely correct on a map.
    #[test]
    fn an_annotated_insert_reads_correctly_in_both_orientations() {
        let gene = filler(300, 5);
        let mut seq = filler(100, 6);
        let start = seq.len();
        seq.extend_from_slice(&gene);
        let end = seq.len();
        seq.extend(filler(100, 7));

        let i = a_tailed(
            &seq,
            vec![Feature {
                kind: "CDS".into(),
                label: "gene".into(),
                start,
                end,
                strand: crate::plasmid::Strand::Forward,
                qualifiers: vec![("label".into(), "gene".into())],
            }],
        )
        .unwrap();
        let v = t_vector(&pbr322(), 100).unwrap();
        let ta = clone_in(&v, &i).unwrap();

        for p in ta.as_plasmids("pTA", "insert") {
            let f = p.features.iter().find(|f| f.label == "gene").expect("the gene must survive");
            let bases = p.subseq(f.start, f.end);
            let read = if f.strand == crate::plasmid::Strand::Reverse {
                dna::revcomp(&bases)
            } else {
                bases
            };
            assert_eq!(read, gene, "the bases under the annotation must be the gene itself");
        }
    }

    /// Flipping a piece twice has to put every annotation back, or `shift`
    /// is wrong and every reverse product is quietly misplaced.
    #[test]
    fn flipping_an_a_tailed_piece_twice_is_the_identity() {
        let i = a_tailed(
            &filler(400, 8),
            vec![Feature {
                kind: "CDS".into(),
                label: "x".into(),
                start: 50,
                end: 200,
                strand: crate::plasmid::Strand::Forward,
                qualifiers: vec![],
            }],
        )
        .unwrap();
        let twice = i.flipped().flipped();
        assert_eq!(twice.top, i.top);
        assert_eq!(twice.features, i.features);
    }

    /// The question TA leaves you with, answered by reusing the gel.
    #[test]
    fn it_says_which_digest_tells_the_two_orientations_apart() {
        let v = t_vector(&pbr322(), 100).unwrap();
        let i = a_tailed(&filler(1200, 9), vec![]).unwrap();
        let ta = clone_in(&v, &i).unwrap();
        let s = ta.how_to_tell("pTA", "insert").expect("two orientations to tell apart");
        assert!(
            !s.choices.is_empty(),
            "a 1.2 kb insert in pBR322 should be distinguishable by some digest"
        );
    }
}
