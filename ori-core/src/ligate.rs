//! Restriction cloning: cut two molecules, and see what joins to what.
//!
//! The oldest way of putting a gene into a plasmid and still the commonest.
//! Cut the vector with two enzymes, cut the same two out of a donor, mix,
//! ligate. Gibson and Golden Gate are in [`crate::assembly`]; this is the
//! method most benches still use most days, and it has its own questions.
//!
//! Three of them, and they are what this module exists to answer:
//!
//! - **Will the ends join at all?** Two cut ends anneal when they expose the
//!   same single-stranded overhang. That is why BamHI and BglII fragments
//!   ligate to each other — both leave `GATC` — while KpnI and Acc65I do
//!   not, although both leave `GTAC`: one of them is a 3′ overhang and the
//!   other a 5′, and they cannot pair.
//! - **Which way round does the insert go in?** Two different overhangs mean
//!   one orientation and a plasmid you can trust. One overhang at both ends
//!   means both ways round, and half your colonies are backwards.
//! - **Does the vector close on itself?** If its two ends are compatible it
//!   will re-ligate with no insert at all, which is where a plate of
//!   background colonies comes from. Worth being told before the ligation,
//!   not after the sequencing.
//!
//! Nothing here is special-cased per enzyme. A junction is built by joining
//! the two top strands, and whether a site survives it is answered by looking
//! for the site in the product — so BamHI + BglII giving `GGATCT`, which is
//! neither, falls out of the arithmetic rather than being written down
//! somewhere as a fact to be kept up to date.

use crate::dna;
use crate::enzymes::{self, CutSite, Enzyme, Overhang};
use crate::plasmid::Plasmid;

/// One end of a cut piece of DNA.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct End {
    pub kind: Overhang,
    /// The single-stranded bases, read 5′→3′ along the strand that sticks
    /// out. Empty for a blunt end.
    pub seq: Vec<u8>,
    /// The enzyme that made this end.
    pub enzyme: &'static str,
}

impl End {
    /// Can these two ends be ligated to each other?
    ///
    /// They anneal when they expose the same overhang in the same direction.
    /// The direction is half the rule and the half that gets forgotten: a 3′
    /// `GTAC` and a 5′ `GTAC` are different ends that cannot pair, however
    /// alike they read.
    pub fn joins(&self, other: &End) -> bool {
        self.kind == other.kind && self.seq == other.seq
    }

    /// A blunt end will join any other blunt end, which is what makes blunt
    /// cloning easy to do and hard to control.
    pub fn is_blunt(&self) -> bool {
        self.kind == Overhang::Blunt
    }
}

/// A piece of double-stranded DNA with the ends a digest gave it.
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    /// The top strand, 5′→3′, running from one top-strand cut to the next.
    /// Each overhang belongs to exactly one piece's top strand, which is
    /// what makes joining two pieces a matter of concatenating them.
    pub top: Vec<u8>,
    /// The other strand, also 5′→3′, so a flipped piece is the two swapped.
    pub bottom: Vec<u8>,
    pub left: End,
    pub right: End,
    /// Where the top strand started on the molecule it came from, 0-based.
    pub from: usize,
}

impl Piece {
    /// Length in base pairs, counting the duplex and both overhangs once.
    pub fn len(&self) -> usize {
        self.top.len().max(self.bottom.len())
    }

    pub fn is_empty(&self) -> bool {
        self.top.is_empty() && self.bottom.is_empty()
    }

    /// Could this piece exist as a molecule?
    ///
    /// A piece has to be long enough to carry both of its overhangs: four
    /// single-stranded bases at one end and four at the other need eight
    /// bases to hang off. Anything shorter is not a short fragment, it is two
    /// cuts so close together that neither end is the end it claims to be.
    ///
    /// The two strands also have to be nearly the same length: the only
    /// bases that are on one strand and not the other are the overhangs, so
    /// the difference between the strands cannot exceed them.
    ///
    /// This is not hypothetical, and it is what a big catalogue brings in.
    /// AatII and ZraI both read GACGTC — AatII cutting 5/1 for a 3′ ACGT
    /// overhang, ZraI 3/3 for a blunt end — so a digest with both of them
    /// cuts every site twice, two bases apart. On pBR322 that gives two
    /// "pieces" whose top strands are 2 and 4,359 bases against bottom
    /// strands of 4,359 and 2: a molecule 4 kb single-stranded down one side,
    /// which is not a fragment at all. Counting pieces cannot see it (there
    /// are exactly two, as a working digest would give) and neither can
    /// comparing lengths, since both report 4,359. With 53 enzymes no pair
    /// did this; with 603 several do, and the planner was offering them.
    pub fn could_exist(&self) -> bool {
        let overhangs = self.left.seq.len() + self.right.seq.len();
        self.len() >= overhangs && self.top.len().abs_diff(self.bottom.len()) <= overhangs
    }

    /// The same piece the other way up.
    ///
    /// Turning a duplex over swaps which strand is read as the top and which
    /// end is on the left. The overhangs themselves do not change: each is
    /// the same physical single strand, and reading it 5′→3′ gives the same
    /// bases whichever way the molecule is laid down.
    pub fn flipped(&self) -> Piece {
        Piece {
            top: self.bottom.clone(),
            bottom: self.top.clone(),
            left: self.right.clone(),
            right: self.left.clone(),
            from: self.from,
        }
    }

    /// Will this piece close into a circle on its own?
    ///
    /// For a vector that is the question behind every plate of background
    /// colonies: cut with one enzyme, or with two leaving the same overhang,
    /// and it will happily re-ligate with no insert in it.
    pub fn self_closes(&self) -> bool {
        self.right.joins(&self.left)
    }
}

/// Cut a molecule with a set of enzymes and keep the ends.
///
/// Pieces come back in the order they sit on the molecule. A circular
/// molecule cut once gives one linear piece; cut `k` times it gives `k`.
/// A linear molecule cut `k` times gives `k + 1`, and the two outermost
/// pieces keep the ends the molecule already had, which this reports as
/// blunt from no enzyme — that is what the file says, and anything else
/// would be inventing chemistry Ori was not told about.
pub fn cut(p: &Plasmid, with: &[&'static Enzyme]) -> Vec<Piece> {
    let n = p.len();
    if n == 0 {
        return vec![];
    }
    // Every cut, as (top cut, bottom cut, enzyme), deduplicated by top cut
    // the way a real digest is: two enzymes cutting in the same place cut
    // once.
    let mut cuts: Vec<(usize, usize, &'static str)> = Vec::new();
    for e in with {
        for s in enzymes::find_sites(&p.seq, p.circular, e) {
            cuts.push((s.cut, bottom_cut(&s, n), e.name));
        }
    }
    cuts.sort_by_key(|c| c.0);
    cuts.dedup_by_key(|c| c.0);
    if cuts.is_empty() {
        return vec![];
    }

    let mut out = Vec::new();
    if p.circular {
        for i in 0..cuts.len() {
            let a = cuts[i];
            let b = cuts[(i + 1) % cuts.len()];
            out.push(piece_between(p, a, b));
        }
    } else {
        // The molecule's own ends are ends too, and nothing made them.
        let first = (0usize, 0usize, "");
        let last = (n, n, "");
        let mut all = vec![first];
        all.extend(cuts.iter().copied().filter(|c| c.0 > 0 && c.0 < n));
        all.push(last);
        for w in all.windows(2) {
            out.push(piece_between(p, w[0], w[1]));
        }
    }
    out
}

/// Where the bottom strand is cut, in top-strand coordinates.
///
/// A site found on the bottom strand is the enzyme reading the other way, so
/// its two cuts are mirrored through the site. Getting this wrong gives an
/// overhang of the right length and the wrong bases, which looks entirely
/// plausible right up until the ligation fails.
fn bottom_cut(s: &CutSite, n: usize) -> usize {
    let m = s.enzyme.site.len() as i64;
    let at = if s.reverse {
        s.site_start as i64 + m - s.enzyme.cut_top as i64
    } else {
        s.site_start as i64 + s.enzyme.cut_bottom as i64
    };
    at.rem_euclid(n as i64) as usize
}

fn piece_between(p: &Plasmid, a: (usize, usize, &'static str), b: (usize, usize, &'static str)) -> Piece {
    let n = p.len();
    let (ta, ba, ea) = a;
    let (tb, bb, eb) = b;
    let top = p.subseq(ta, tb);
    let bottom = dna::revcomp(&p.subseq(ba, bb));
    Piece {
        top,
        bottom,
        left: end_at(p, ta, ba, ea, true),
        right: end_at(p, tb, bb, eb, false),
        from: ta % n.max(1),
    }
}

/// The end a cut leaves, described by what sticks out.
///
/// `left` says which side of the cut this piece is on, which decides which
/// strand protrudes and therefore which bases are read.
fn end_at(p: &Plasmid, top: usize, bottom: usize, enzyme: &'static str, left: bool) -> End {
    let n = p.len();
    let ahead = (bottom + n - top) % n.max(1);
    let behind = (top + n - bottom) % n.max(1);
    if top == bottom {
        return End { kind: Overhang::Blunt, seq: vec![], enzyme };
    }
    // A 5′ overhang on the top strand at a left end is the same cut seen as
    // a 5′ overhang on the bottom strand at a right end, so both sides read
    // the same bases — which is exactly why two ends of one enzyme join.
    if ahead <= behind {
        // Bottom cut is downstream of the top cut: a 5′ overhang.
        let bases = p.subseq(top, bottom);
        let seq = if left { bases } else { dna::revcomp(&bases) };
        End { kind: Overhang::FivePrime(ahead as u32), seq, enzyme }
    } else {
        // Bottom cut is upstream: a 3′ overhang.
        let bases = p.subseq(bottom, top);
        let seq = if left { dna::revcomp(&bases) } else { bases };
        End { kind: Overhang::ThreePrime(behind as u32), seq, enzyme }
    }
}

/// Which way round the insert went in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Orientation {
    /// As the donor had it.
    Forward,
    /// Turned over.
    Reverse,
}

/// A plasmid that would come out of a ligation.
#[derive(Debug, Clone, PartialEq)]
pub struct Ligation {
    pub orientation: Orientation,
    /// The product, as a circle.
    pub seq: Vec<u8>,
    /// Where the insert sits in the product, `[start, end)`.
    pub insert_at: (usize, usize),
    /// Enzyme sites rebuilt by the junctions, by name and position.
    pub sites_kept: Vec<(&'static str, usize)>,
    /// Enzymes whose ends were joined but whose site the junction did not
    /// rebuild — a hybrid like BamHI into BglII, which cuts with neither.
    pub sites_lost: Vec<&'static str>,
}

impl Ligation {
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }
}

/// Every way this insert goes into this vector.
///
/// Empty when the ends do not match at all. One answer means directional
/// cloning: the insert can only go in one way round, which is the whole
/// reason for cutting with two different enzymes. Two answers mean it goes
/// in either way and half the colonies will be backwards.
pub fn insert_into(vector: &Piece, insert: &Piece) -> Vec<Ligation> {
    let mut out = Vec::new();
    for (orientation, piece) in
        [(Orientation::Forward, insert.clone()), (Orientation::Reverse, insert.flipped())]
    {
        if !vector.right.joins(&piece.left) || !piece.right.joins(&vector.left) {
            continue;
        }
        let mut seq = vector.top.clone();
        let insert_at = (seq.len(), seq.len() + piece.top.len());
        seq.extend_from_slice(&piece.top);
        let (kept, lost) = sites_at_junctions(&seq, &[(vector.right.clone(), piece.left.clone()), (piece.right.clone(), vector.left.clone())], &[insert_at.0, 0]);
        out.push(Ligation { orientation, seq, insert_at, sites_kept: kept, sites_lost: lost });
    }
    out
}

/// Which of the enzymes that made these junctions can still cut them.
///
/// Answered by looking at the product rather than from a table of which
/// enzymes are compatible with which: a junction either holds the site or it
/// does not, and the sequence is right there to be read.
fn sites_at_junctions(
    seq: &[u8],
    joined: &[(End, End)],
    at: &[usize],
) -> (Vec<(&'static str, usize)>, Vec<&'static str>) {
    let n = seq.len();
    let mut kept = Vec::new();
    let mut lost = Vec::new();
    for (i, (a, b)) in joined.iter().enumerate() {
        let here = at.get(i).copied().unwrap_or(0);
        for name in [a.enzyme, b.enzyme] {
            if name.is_empty() || kept.iter().any(|(k, _)| *k == name) || lost.contains(&name) {
                continue;
            }
            let Some(e) = Enzyme::by_name(name) else { continue };
            // Only sites touching this junction count: the same enzyme may
            // cut elsewhere in the product, which says nothing about whether
            // the join rebuilt its site.
            let span = e.site.len();
            let found = enzymes::find_sites(seq, true, e).into_iter().any(|s| {
                let d = (s.site_start + n - here) % n.max(1);
                d < span || (here + n - s.site_start) % n.max(1) <= span
            });
            if found {
                kept.push((name, here));
            } else {
                lost.push(name);
            }
        }
    }
    (kept, lost)
}

/// How many ways of doing one cloning are worth listing. Past a dozen this
/// is a catalogue rather than an answer.
pub const MAX_PLANS: usize = 12;

/// A way of doing this cloning.
#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    /// One enzyme cutting twice, or two cutting once each.
    pub enzymes: Vec<&'static str>,
    /// The product. The insert is the way round the donor had it where that
    /// ligation works at all; where only the other way round joins, this is
    /// that one and says so in its own `orientation`. Two ends can be
    /// compatible in one direction and not the other — a 3-base overhang
    /// meeting a 4-base one — and claiming the donor's orientation when it
    /// cannot happen would be describing a plasmid nobody can build.
    pub product: Ligation,
    /// The insert goes in either way round, so half the colonies will be
    /// backwards. False is the thing to aim for.
    pub both_ways: bool,
    /// The cut vector will re-ligate with no insert in it. Not fatal —
    /// phosphatase is the usual answer — but it decides what the plate
    /// looks like, so it is said rather than left to be discovered.
    pub self_closes: bool,
    pub insert_len: usize,
    /// Bases of the donor carried along either side of what was asked for.
    pub extra: usize,
}

impl Plan {
    /// Cloning that can only go one way and cannot give an empty vector:
    /// the reason for reaching for two different enzymes.
    pub fn clean(&self) -> bool {
        !self.both_ways && !self.self_closes
    }
}

/// Which digests would put `want` from the donor into this vector.
///
/// Both molecules' site tables are passed in because the caller already has
/// them — Ori's app memoises one per molecule — and searching every enzyme
/// against both sequences again for each candidate pair would be the
/// slowest thing in the program.
///
/// **The larger of the two vector pieces is taken as the backbone.** A
/// vector is cut in its cloning site and the piece worth keeping is the
/// other one, which is nearly always true and is better stated than
/// silently assumed.
pub fn plans(
    vector: &Plasmid,
    v_sites: &[(&'static Enzyme, Vec<CutSite>)],
    donor: &Plasmid,
    d_sites: &[(&'static Enzyme, Vec<CutSite>)],
    want: (usize, usize),
) -> Vec<Plan> {
    let (vn, dn) = (vector.len(), donor.len());
    let want_len = donor.region_len(want.0, want.1);
    if vn == 0 || dn == 0 || want_len == 0 || want_len >= dn {
        return vec![];
    }
    // A cut inside what we want to keep would cut the insert in half.
    let inside = |cut: usize| {
        let off = (cut + dn - want.0 % dn.max(1)) % dn.max(1);
        off > 0 && off < want_len
    };
    let cuts_of = |table: &[(&'static Enzyme, Vec<CutSite>)], e: &Enzyme| -> Vec<usize> {
        table
            .iter()
            .find(|(x, _)| x.name == e.name)
            .map(|(_, c)| {
                let mut v: Vec<usize> = c.iter().map(|s| s.cut).collect();
                v.sort_unstable();
                v.dedup();
                v
            })
            .unwrap_or_default()
    };

    // Enzymes that could take part at all: they cut the vector, not too
    // often, and they do not cut through the fragment being moved.
    //
    // Prototypes only, and for a planner that pairs enzymes the reason is
    // sharper than elsewhere: with every interchangeable name in, the pairs
    // grow as the square, so the eight enzymes reading GATC would make 28
    // pairs of the same digest and bury every genuinely different plan.
    let usable: Vec<(&'static Enzyme, Vec<usize>, Vec<usize>)> = v_sites
        .iter()
        .filter(|(e, _)| e.prototype)
        .filter_map(|(e, _)| {
            let v = cuts_of(v_sites, e);
            let d = cuts_of(d_sites, e);
            if v.is_empty() || v.len() > 2 || d.is_empty() || d.iter().any(|&c| inside(c)) {
                return None;
            }
            Some((*e, v, d))
        })
        .collect();

    let mut out: Vec<Plan> = Vec::new();
    let mut consider = |es: Vec<&'static Enzyme>| {
        let refs: Vec<&'static Enzyme> = es.clone();
        let v_pieces = cut(vector, &refs);
        let d_pieces = cut(donor, &refs);
        if v_pieces.len() != 2 || d_pieces.len() < 2 {
            return;
        }
        // Two cuts too close together to leave real ends: see
        // `Piece::could_exist`. Counting the pieces cannot notice this —
        // AatII + ZraI gives the vector exactly two of them — so it is asked
        // of each piece instead.
        if !v_pieces.iter().chain(d_pieces.iter()).all(Piece::could_exist) {
            return;
        }
        // The backbone is the larger piece; the insert is the donor piece
        // that holds all of what was asked for.
        let backbone = if v_pieces[0].top.len() >= v_pieces[1].top.len() { &v_pieces[0] } else { &v_pieces[1] };
        let Some(insert) = d_pieces.iter().find(|piece| holds(donor, piece, want, want_len)) else { return };
        let made = insert_into(backbone, insert);
        let Some(forward) = made.iter().find(|l| l.orientation == Orientation::Forward).or(made.first()) else {
            return;
        };
        let mut names: Vec<&'static str> = es.iter().map(|e| e.name).collect();
        names.sort_unstable();
        names.dedup();
        // Measured from the product rather than from the piece: the two
        // strands of a piece differ in length when its ends are different
        // kinds, so "how long is the insert" only has one answer once it is
        // in and the way round it went in is known.
        let in_len = forward.insert_at.1.saturating_sub(forward.insert_at.0);
        out.push(Plan {
            enzymes: names,
            both_ways: made.len() > 1,
            self_closes: backbone.self_closes(),
            insert_len: in_len,
            extra: in_len.saturating_sub(want_len),
            product: forward.clone(),
        });
    };

    for (i, (e, ev, ed)) in usable.iter().enumerate() {
        // One enzyme doing the whole job: twice in the vector, twice in the
        // donor either side of what we want.
        if ev.len() == 2 && ed.len() >= 2 {
            consider(vec![*e]);
        }
        for (f, fv, fd) in usable.iter().skip(i + 1) {
            if ev.len() == 1 && fv.len() == 1 && !ed.is_empty() && !fd.is_empty() {
                consider(vec![*e, *f]);
            }
        }
    }

    // What to do first: cloning that can only go one way and cannot give an
    // empty vector, then the one carrying least spare DNA, then by name so
    // the same question always gets the same answer in the same order.
    out.sort_by(|a, b| {
        b.clean()
            .cmp(&a.clean())
            .then_with(|| a.extra.cmp(&b.extra))
            .then_with(|| a.enzymes.len().cmp(&b.enzymes.len()))
            .then_with(|| a.enzymes.cmp(&b.enzymes))
    });
    out.dedup_by(|a, b| a.enzymes == b.enzymes);
    out.truncate(MAX_PLANS);
    out
}

/// Does this piece carry the whole of the region asked for?
fn holds(donor: &Plasmid, piece: &Piece, want: (usize, usize), want_len: usize) -> bool {
    let n = donor.len();
    if piece.top.len() < want_len {
        return false;
    }
    let off = (want.0 + n - piece.from % n.max(1)) % n.max(1);
    off + want_len <= piece.top.len()
}

/// Turn a ligation into a plasmid, named and annotated with the insert.
pub fn to_plasmid(l: &Ligation, name: &str, insert_label: &str) -> Plasmid {
    use crate::plasmid::{Feature, Strand};
    let mut features = vec![];
    if l.insert_at.1 > l.insert_at.0 {
        features.push(Feature {
            kind: "misc_feature".into(),
            label: insert_label.to_string(),
            start: l.insert_at.0,
            end: l.insert_at.1 % l.seq.len().max(1),
            strand: Strand::Forward,
            qualifiers: vec![("label".into(), insert_label.to_string())],
        });
    }
    Plasmid {
        name: name.to_string(),
        description: String::new(),
        seq: l.seq.clone(),
        circular: true,
        features,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plasmid(seq: &str, circular: bool) -> Plasmid {
        Plasmid {
            name: "t".into(),
            description: String::new(),
            seq: seq.as_bytes().to_vec(),
            circular,
            features: vec![],
        }
    }

    fn enz(name: &str) -> &'static Enzyme {
        Enzyme::by_name(name).unwrap()
    }

    fn pbr322() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap()
    }

    /// The overhang is what decides everything else, so it is checked
    /// against the chemistry: EcoRI leaves a four-base 5′ AATT at both ends
    /// of its cut, which is why a plasmid cut with it can close again.
    #[test]
    fn a_cut_leaves_the_overhang_the_enzyme_is_known_for() {
        // One EcoRI site in a circle: one linear piece, both ends its own.
        let p = plasmid("AAAAGAATTCAAAAAAAAAA", true);
        let pieces = cut(&p, &[enz("EcoRI")]);
        assert_eq!(pieces.len(), 1);
        let piece = &pieces[0];
        assert_eq!(piece.left.kind, Overhang::FivePrime(4));
        assert_eq!(piece.left.seq, b"AATT".to_vec());
        assert_eq!(piece.right.kind, Overhang::FivePrime(4));
        assert_eq!(piece.right.seq, b"AATT".to_vec());
        // So it closes on itself, which is why a single-cut vector gives a
        // plate of empty colonies.
        assert!(piece.self_closes());
        // And the top strand is the whole molecule, read from the cut.
        assert_eq!(piece.top.len(), p.len());
        assert_eq!(piece.bottom.len(), p.len());
    }

    /// A 3′ cutter, where the other strand protrudes. KpnI is GGTAC^C and
    /// leaves a 3′ GTAC — the same letters as Acc65I's 5′ GTAC and not the
    /// same end at all.
    #[test]
    fn a_three_prime_cutter_leaves_a_three_prime_overhang() {
        let p = plasmid("AAAAGGTACCAAAAAAAAAA", true);
        let k = &cut(&p, &[enz("KpnI")])[0];
        assert_eq!(k.left.kind, Overhang::ThreePrime(4));
        assert_eq!(k.left.seq, b"GTAC".to_vec());
        assert_eq!(k.right.seq, b"GTAC".to_vec());

        let q = plasmid("AAAAGGTACCAAAAAAAAAA", true);
        let a = &cut(&q, &[enz("Acc65I")])[0];
        assert_eq!(a.left.kind, Overhang::FivePrime(4));
        assert_eq!(a.left.kind, Overhang::FivePrime(4));
        assert_eq!(a.left.seq, b"GTAC".to_vec());
        // Same letters, different ends: these must not be joinable.
        assert!(!k.right.joins(&a.left), "a 3′ GTAC cannot pair with a 5′ GTAC");
        assert!(k.right.joins(&k.left));
    }

    /// Why anybody cares: BamHI and BglII leave the same GATC and their
    /// fragments ligate, while the junction is a site for neither.
    #[test]
    fn different_enzymes_that_leave_the_same_overhang_join_and_lose_both_sites() {
        let vector = plasmid("TTTTTGGATCCTTTTTTTTTTTTTTTTTTTTGGATCCTTTTT", true);
        let donor = plasmid("CCCCCAGATCTCCCCCCCCCCCCCCCCCCCCAGATCTCCCCC", true);
        let v = cut(&vector, &[enz("BamHI")]);
        let d = cut(&donor, &[enz("BglII")]);
        assert_eq!(v.len(), 2);
        assert_eq!(d.len(), 2);
        assert!(v[0].right.joins(&d[0].left), "GATC should join GATC");

        let out = insert_into(&v[0], &d[0]);
        assert_eq!(out.len(), 2, "one overhang at both ends means both ways round");
        let l = &out[0];
        assert_eq!(l.seq.len(), v[0].len() + d[0].len());
        // Neither enzyme can cut what the join made.
        assert!(l.sites_kept.is_empty(), "{:?}", l.sites_kept);
        assert!(l.sites_lost.contains(&"BamHI") && l.sites_lost.contains(&"BglII"), "{:?}", l.sites_lost);
        // And the junction really is the hybrid, by reading it.
        let at = l.insert_at.0;
        let junction = String::from_utf8_lossy(&l.seq[at - 1..at + 5]).to_string();
        assert_eq!(junction, "GGATCT", "the join of G^GATCC and A^GATCT");
    }

    /// Two ends of the same enzyme rebuild its site, which is what makes a
    /// construct re-cuttable — the thing you check a clone with.
    #[test]
    fn the_same_enzyme_at_both_ends_rebuilds_its_site() {
        let vector = plasmid("TTTTTGGATCCTTTTTTTTTTTTTTTTTTTTGGATCCTTTTT", true);
        let donor = plasmid("CCCCCGGATCCCCCCCCCCCCCCCCCCCCCGGATCCCCCCC", true);
        let v = cut(&vector, &[enz("BamHI")]);
        let d = cut(&donor, &[enz("BamHI")]);
        let out = insert_into(&v[0], &d[0]);
        assert!(!out.is_empty());
        let l = &out[0];
        assert!(l.sites_kept.iter().any(|(n, _)| *n == "BamHI"), "{:?} {:?}", l.sites_kept, l.sites_lost);
        assert!(l.sites_lost.is_empty(), "{:?}", l.sites_lost);
    }

    /// The reason for cutting with two different enzymes: the insert can
    /// only go in one way round, so every colony is the right one.
    #[test]
    fn two_different_overhangs_mean_one_orientation_only() {
        // EcoRI ... HindIII in both, in the same order.
        let vector = plasmid("TTTTTGAATTCTTTTTTTTTTTTTTTAAGCTTTTTTTT", true);
        let donor = plasmid("CCCCCGAATTCCCCCCGGGCCCCCCCAAGCTTCCCCCC", true);
        let v = cut(&vector, &[enz("EcoRI"), enz("HindIII")]);
        let d = cut(&donor, &[enz("EcoRI"), enz("HindIII")]);
        // The vector piece running HindIII -> EcoRI is the backbone.
        let back = v.iter().find(|p| p.left.enzyme == "HindIII" && p.right.enzyme == "EcoRI").unwrap();
        let ins = d.iter().find(|p| p.left.enzyme == "EcoRI" && p.right.enzyme == "HindIII").unwrap();
        let out = insert_into(back, ins);
        assert_eq!(out.len(), 1, "directional cloning gives exactly one product");
        assert_eq!(out[0].orientation, Orientation::Forward);
        // A backbone cut this way cannot close on itself either.
        assert!(!back.self_closes(), "two different overhangs cannot re-ligate");
        // Both sites survive, since each end met its own enzyme.
        let kept: Vec<&str> = out[0].sites_kept.iter().map(|(n, _)| *n).collect();
        assert!(kept.contains(&"EcoRI") && kept.contains(&"HindIII"), "{kept:?}");
    }

    /// Turning a piece over has to give the same molecule read the other
    /// way, or an insert put in backwards would be a different sequence
    /// rather than the same one reversed.
    #[test]
    fn flipping_a_piece_reverse_complements_it_and_swaps_its_ends() {
        let p = plasmid("TTTTTGAATTCTTTTTGGGCCCTTAAGCTTTTTTT", true);
        let pieces = cut(&p, &[enz("EcoRI"), enz("HindIII")]);
        for piece in &pieces {
            let f = piece.flipped();
            assert_eq!(f.top, piece.bottom);
            assert_eq!(f.bottom, piece.top);
            assert_eq!(f.left, piece.right);
            assert_eq!(f.right, piece.left);
            // The bottom strand really is the reverse complement of the
            // duplex, so a flip is not quietly losing an overhang.
            assert_eq!(f.flipped(), *piece);
            assert_eq!(f.len(), piece.len());
        }
    }

    /// An insert put in backwards is the reverse complement of the one put
    /// in forwards, in the same vector. Checked by reading the product.
    #[test]
    fn the_reverse_product_carries_the_reverse_complement_of_the_insert() {
        let vector = plasmid("TTTTTGGATCCTTTTTTTTTTTTTTTTTTTTGGATCCTTTTT", true);
        let donor = plasmid("CCCAAGGATCCGGGTTTACGTACCCGGATCCAACCC", true);
        let v = cut(&vector, &[enz("BamHI")]);
        let d = cut(&donor, &[enz("BamHI")]);
        let out = insert_into(&v[0], &d[0]);
        assert_eq!(out.len(), 2);
        let fwd = out.iter().find(|l| l.orientation == Orientation::Forward).unwrap();
        let rev = out.iter().find(|l| l.orientation == Orientation::Reverse).unwrap();
        assert_eq!(fwd.seq.len(), rev.seq.len());
        // The duplex core — the insert without the overhangs it shares with
        // the vector — is what turns over. The overhang bases themselves sit
        // on the other side of each junction, so comparing the whole insert
        // window would be comparing two differently placed windows.
        let core = &d[0].top[4..];
        let fwd_str = String::from_utf8_lossy(&fwd.seq).to_string();
        let rev_str = String::from_utf8_lossy(&rev.seq).to_string();
        assert!(fwd_str.contains(&String::from_utf8_lossy(core).to_string()), "forward product should carry the insert as it was");
        let flipped = dna::revcomp(core);
        assert!(rev_str.contains(&String::from_utf8_lossy(&flipped).to_string()), "reverse product should carry it turned over");
        assert_ne!(core.to_vec(), flipped, "the test insert is not its own palindrome");
    }

    /// Ends that share no overhang do not join, and saying so is the answer:
    /// a ligation that cannot happen must not be offered as a product.
    #[test]
    fn ends_that_do_not_match_give_no_product() {
        let vector = plasmid("TTTTTGAATTCTTTTTTTTTTTTTTTTTGAATTCTTTTT", true);
        let donor = plasmid("CCCCCGGTACCCCCCCCCCCCCCCCCCCGGTACCCCCCC", true);
        let v = cut(&vector, &[enz("EcoRI")]);
        let d = cut(&donor, &[enz("KpnI")]);
        assert!(insert_into(&v[0], &d[0]).is_empty(), "AATT must not join GTAC");
    }

    /// Blunt ends join anything blunt, which is what makes blunt cloning
    /// easy to do and impossible to control.
    #[test]
    fn blunt_joins_blunt_whatever_made_it() {
        let vector = plasmid("TTTTTGATATCTTTTTTTTTTTTTTTTGATATCTTTTT", true);
        let donor = plasmid("CCCCCGTTAACCCCCCCCCCCCCCCCCGTTAACCCCCC", true);
        let v = cut(&vector, &[enz("EcoRV")]);
        let d = cut(&donor, &[enz("HpaI")]);
        assert!(v[0].left.is_blunt() && d[0].left.is_blunt());
        let out = insert_into(&v[0], &d[0]);
        assert_eq!(out.len(), 2, "blunt goes in either way round");
        // And neither site is rebuilt by a blunt join of two different
        // enzymes, which the product says for itself.
        assert!(out[0].sites_kept.is_empty(), "{:?}", out[0].sites_kept);
    }

    /// The planner's whole job: say which enzymes to use. For a fragment of
    /// pUC19 going into pBR322, the answers must be real digests that give
    /// a real product, which is checked by rebuilding each one.
    #[test]
    /// Two enzymes reading the same site at different offsets are not a
    /// double digest, and the planner used to offer them because counting
    /// pieces cannot tell: AatII + ZraI cuts pBR322 into exactly two, as a
    /// working digest would. What gives it away is the strands — 2 bases
    /// against 4,359 — so that is what is asked.
    #[test]
    fn two_enzymes_reading_one_site_are_not_a_double_digest() {
        let v = pbr322();
        let es: Vec<&'static Enzyme> =
            ["AatII", "ZraI"].iter().filter_map(|n| Enzyme::by_name(n)).collect();
        assert_eq!(es.len(), 2);
        assert_eq!(es[0].site, es[1].site, "the whole point is one site, two offsets");

        let pieces = cut(&v, &es);
        assert_eq!(pieces.len(), 2, "counting pieces is exactly what cannot see this");
        assert!(
            pieces.iter().all(|p| !p.could_exist()),
            "a 2-base strand opposite a 4 kb one is not a fragment"
        );

        // So no plan is built on it.
        let donor = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "d").unwrap();
        let v_sites = enzymes::find_all(&v.seq, v.circular);
        let d_sites = enzymes::find_all(&donor.seq, donor.circular);
        let out = plans(&v, &v_sites, &donor, &d_sites, (400, 450));
        assert!(
            !out.iter().any(|p| p.enzymes.iter().any(|n| n == &"ZraI")),
            "a digest that cannot exist was offered"
        );
        // And a real blunt pair is still fine, so this did not refuse too much.
        assert!(!out.is_empty(), "the planner now refuses everything");
    }

    #[test]
    fn the_planner_offers_digests_that_really_work() {
        let vector = pbr322();
        let donor = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "d").unwrap();
        let v_sites = enzymes::find_all(&vector.seq, vector.circular);
        let d_sites = enzymes::find_all(&donor.seq, donor.circular);
        let want = (400usize, 450usize);
        let out = plans(&vector, &v_sites, &donor, &d_sites, want);
        assert!(!out.is_empty(), "no way of cloning a 50 bp piece of pUC19 into pBR322");
        for plan in &out {
            // Every plan is a digest that gives the product it claims.
            let es: Vec<&'static Enzyme> = plan.enzymes.iter().filter_map(|n| Enzyme::by_name(n)).collect();
            assert_eq!(es.len(), plan.enzymes.len());
            let v_pieces = cut(&vector, &es);
            let d_pieces = cut(&donor, &es);
            assert_eq!(v_pieces.len(), 2, "{:?} should cut the vector twice", plan.enzymes);
            let backbone = if v_pieces[0].top.len() >= v_pieces[1].top.len() { &v_pieces[0] } else { &v_pieces[1] };
            let insert = d_pieces
                .iter()
                .find(|p| !insert_into(backbone, p).is_empty() && p.top.len().abs_diff(plan.insert_len) <= 8)
                .unwrap_or_else(|| panic!("{:?}: no donor piece ligates", plan.enzymes));
            let made = insert_into(backbone, insert);
            assert!(!made.is_empty(), "{:?} claims a product that does not ligate", plan.enzymes);
            assert_eq!(made.len() > 1, plan.both_ways, "{:?}", plan.enzymes);
            // The product is the backbone plus the insert as it went in.
            assert_eq!(
                plan.product.seq.len(),
                backbone.top.len() + plan.insert_len,
                "{:?} ({:?})",
                plan.enzymes,
                plan.product.orientation
            );
            // And the product really carries what was asked for.
            let region = donor.subseq(want.0, want.1);
            let made_str = String::from_utf8_lossy(&plan.product.seq).to_string();
            let want_str = String::from_utf8_lossy(&region).to_string();
            let flipped = String::from_utf8_lossy(&dna::revcomp(&region)).to_string();
            assert!(
                made_str.contains(&want_str) || made_str.contains(&flipped),
                "{:?}: the product does not carry the fragment",
                plan.enzymes
            );
        }
    }

    /// A plan that can only go in one way and cannot give an empty vector is
    /// the one to reach for, so it is the one listed first.
    #[test]
    fn directional_plans_come_before_the_ones_that_need_watching() {
        let vector = pbr322();
        let donor = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "d").unwrap();
        let v_sites = enzymes::find_all(&vector.seq, vector.circular);
        let d_sites = enzymes::find_all(&donor.seq, donor.circular);
        let out = plans(&vector, &v_sites, &donor, &d_sites, (400, 450));
        let mut seen_messy = false;
        for plan in &out {
            if plan.clean() {
                assert!(!seen_messy, "a clean plan listed after a messy one: {:?}", plan.enzymes);
            } else {
                seen_messy = true;
            }
            // A plan using one enzyme can always go in both ways and can
            // always re-close; two different ones is how that is avoided.
            if plan.enzymes.len() == 1 {
                assert!(plan.both_ways && plan.self_closes, "{:?}", plan.enzymes);
            }
        }
    }

    /// An enzyme that cuts through the fragment would cut the insert in
    /// half, so it must never be offered however well it cuts the vector.
    #[test]
    fn an_enzyme_that_cuts_the_fragment_is_never_offered() {
        let vector = pbr322();
        let donor = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "d").unwrap();
        let v_sites = enzymes::find_all(&vector.seq, vector.circular);
        let d_sites = enzymes::find_all(&donor.seq, donor.circular);
        // A big region, so plenty of enzymes cut inside it.
        let want = (200usize, 2000usize);
        let want_len = donor.region_len(want.0, want.1);
        for plan in plans(&vector, &v_sites, &donor, &d_sites, want) {
            for name in &plan.enzymes {
                let e = Enzyme::by_name(name).unwrap();
                for s in enzymes::find_sites(&donor.seq, donor.circular, e) {
                    let off = (s.cut + donor.len() - want.0) % donor.len();
                    assert!(off == 0 || off >= want_len, "{name} cuts inside the fragment at {}", s.cut);
                }
            }
        }
    }

    /// Nothing sensible comes of asking for nothing, or for the whole
    /// molecule, and the planner says so rather than offering something.
    #[test]
    fn asking_for_nothing_gets_nothing() {
        let vector = pbr322();
        let donor = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "d").unwrap();
        let v_sites = enzymes::find_all(&vector.seq, vector.circular);
        let d_sites = enzymes::find_all(&donor.seq, donor.circular);
        assert!(plans(&vector, &v_sites, &donor, &d_sites, (10, 10)).is_empty());
        assert!(plans(&vector, &v_sites, &donor, &d_sites, (0, donor.len())).is_empty());
    }

    /// A real plasmid, cut for real: every piece must account for every base
    /// exactly once, or the product of any ligation is wrong by that much.
    #[test]
    fn the_pieces_of_a_real_digest_add_up_to_the_molecule() {
        let p = pbr322();
        for set in [vec!["EcoRI"], vec!["EcoRI", "HindIII"], vec!["BamHI", "SalI", "PstI"]] {
            let es: Vec<&'static Enzyme> = set.iter().map(|n| enz(n)).collect();
            let pieces = cut(&p, &es);
            assert!(!pieces.is_empty(), "{set:?} should cut pBR322");
            let total: usize = pieces.iter().map(|x| x.top.len()).sum();
            assert_eq!(total, p.len(), "{set:?}: top strands must tile the molecule");
            // The two strands of a piece are the same length only when its
            // ends are the same kind. A 5' overhang at one end and a 3' at
            // the other — BamHI and PstI, say — leaves one strand longer by
            // both overhangs, which is what the molecule really looks like.
            for piece in &pieces {
                let d = piece.bottom.len() as i64 - piece.top.len() as i64;
                assert!(d.abs() <= 8, "{set:?}: strands differ by {d}");
            }
        }
    }

    /// Cutting a real vector and putting a real fragment back in must give a
    /// molecule the length of the two pieces, carrying both, and cut by the
    /// enzymes that made it.
    #[test]
    fn a_fragment_goes_back_into_pbr322_and_the_product_reads_right() {
        let p = pbr322();
        let pieces = cut(&p, &[enz("EcoRI"), enz("HindIII")]);
        assert_eq!(pieces.len(), 2, "pBR322 has one of each");
        let (a, b) = (&pieces[0], &pieces[1]);
        let out = insert_into(a, b);
        assert_eq!(out.len(), 1, "two different overhangs: one way round");
        let l = &out[0];
        assert_eq!(l.seq.len(), p.len(), "putting it back gives the plasmid again");
        // And it really is the original molecule, turned to start at a cut.
        let original = String::from_utf8_lossy(&p.seq).to_string();
        let doubled = format!("{original}{original}");
        let made = String::from_utf8_lossy(&l.seq).to_string();
        assert!(doubled.contains(&made), "the product should be pBR322 rotated, not something new");
        let kept: Vec<&str> = l.sites_kept.iter().map(|(n, _)| *n).collect();
        assert!(kept.contains(&"EcoRI") && kept.contains(&"HindIII"), "{kept:?}");
    }

    /// A linear molecule's own ends were not made by an enzyme, and Ori must
    /// not pretend otherwise — nothing says they are ligatable.
    #[test]
    fn the_ends_a_linear_molecule_already_had_are_not_claimed_as_cuts() {
        let p = plasmid("AAAAGAATTCAAAAAAAAAA", false);
        let pieces = cut(&p, &[enz("EcoRI")]);
        assert_eq!(pieces.len(), 2);
        assert_eq!(pieces[0].left.enzyme, "");
        assert_eq!(pieces[0].right.enzyme, "EcoRI");
        assert_eq!(pieces[1].left.enzyme, "EcoRI");
        assert_eq!(pieces[1].right.enzyme, "");
    }

    /// An enzyme whose site is not in the molecule cuts nothing, and a
    /// digest that did not happen gives no pieces rather than one.
    #[test]
    fn an_enzyme_that_does_not_cut_gives_nothing() {
        let p = plasmid("AAAAAAAAAAAAAAAAAAAA", true);
        assert!(cut(&p, &[enz("EcoRI")]).is_empty());
    }
}
