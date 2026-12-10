//! Will anything be made from this?
//!
//! The lost week after the cloning worked. The map is right, the sequencing
//! confirmed it, the gel was clean — and the western is blank, or the plate
//! has no colour, and there is nothing to look at that says why. Four or five
//! things cause almost all of it, and every one of them is arithmetic on
//! annotations the file already carries:
//!
//! - **Nothing drives it.** An insert cloned in the other way round is the
//!   commonest single cause, and a map shows it as a perfectly good arrow
//!   pointing the wrong way past a promoter that cannot see it.
//! - **The promoter upstream belongs to something else.** A gene between the
//!   promoter and the part is not a detail: it is the answer. *E. coli*'s P2
//!   on pBR322 sits 1,865 bases upstream of `rop` with the whole of `tet` in
//!   between, and nobody would call that `rop`'s promoter.
//! - **There is no start codon**, or the frame runs into a stop before the
//!   part is over — a frameshifted insert makes thirty residues of nonsense
//!   and stops.
//! - **The tag is out of frame** with what went in behind it, which is
//!   [`crate::fusion`]'s question and is asked here rather than re-answered.
//!
//! ## What it refuses to do
//!
//! **It says nothing at all about a molecule with no promoter annotated.**
//! A GenBank gene record is not an expression construct and makes no claim to
//! be one; complaining that its CDS has no promoter would be a complaint about
//! the file's purpose, and a tool that cries about every file somebody opens
//! gets switched off. [`survey`] is silent unless the molecule itself says
//! expression was intended. [`check`] always answers, because you asked.
//!
//! **It does not recognise anything.** No promoter is identified by name, no
//! part by sequence: "tac" is read off the label, and a promoter Ori has never
//! heard of counts exactly as much as one it has. That is the same refusal
//! [`crate::annotate`] makes, and for the same reason — recognition needs
//! somebody's catalogue, and this needs nothing but the file in front of it.
//!
//! **It does not invent a ribosome binding site.** Measured over the samples:
//! a Shine-Dalgarno search strict enough to mean anything flags pBR322's `tet`
//! and pGEX's `lacIq`, which are real, expressed genes — so a sequence search
//! for one is a false alarm about the two most familiar genes in the test data.
//! When the file annotates an RBS its *spacing* is checked, which is
//! arithmetic; when it does not, there is nothing to say. Terminators go the
//! same way, and for a blunter reason: 2 of the 22 real files on disk carry
//! one, so "no terminator annotated" is a fact about GenBank files rather than
//! about this construct.
//!
//! **There is no distance cutoff**, because the data says one cannot exist.
//! Nearest-promoter-to-CDS over the sample vectors runs 0, 21, 34, 36, 41, 46,
//! 66, 67, 83 and 118 bases for ten real pairs — and 637 for the eGFP of
//! `p316-IRES-GFP`, which is driven by its TDH3 promoter across an IRES. Any
//! threshold that admits the 637 admits `rop`'s 1,865, so the gap is reported
//! as the measurement it is and the *intervening gene* does the work instead.
//!
//! The start codon rule depends on the host for the same evidential reason:
//! `rop` on pBR322 and `lacIq` on pGEX-4T-1 both begin **GTG**, so an answer
//! that only accepted ATG would call two real bacterial genes broken.

use crate::dna::{self, Host};
use crate::fusion;
use crate::plasmid::{Feature, Plasmid, Strand};

/// Bases allowed between an annotated ribosome binding site and the start
/// codon: the consensus spacing is 5 to 13, and the two annotated on pBR322
/// measure 5 (`rop`) and 7 (`bla`), so the range is widened by one at each
/// end rather than drawn tight around two examples.
pub const RBS_SPACING: (usize, usize) = (4, 14);

/// How far upstream an annotated RBS is looked for. Past this it belongs to
/// something else.
pub const RBS_WINDOW: usize = 30;

/// What is upstream, and how far: the measurement, never a verdict.
#[derive(Debug, Clone, PartialEq)]
pub struct Driver {
    /// The promoter's label, or its kind when the file gave it no label.
    pub label: String,
    /// The promoter feature as `[start, end)` on the top strand.
    pub at: (usize, usize),
    /// Bases between the promoter's 3' end and where this part's reading
    /// begins.
    pub gap: usize,
    /// A CDS of the same direction sitting between the two, if there is one:
    /// the reason to doubt that this promoter drives this part.
    pub behind: Option<String>,
}

/// One reason nothing — or not the right thing — will be made.
#[derive(Debug, Clone, PartialEq)]
pub enum Problem {
    /// Nothing drives it on its own strand, and a promoter on the *other*
    /// strand reads straight over it: the backwards insert, with the evidence
    /// that makes it that rather than a guess.
    Undriven { promoter: String, gap: usize },
    /// Nothing drives it on its own strand and nothing on the other strand
    /// points at it either, so the file simply does not say what transcribes
    /// it. Not fatal: `bla` in a yeast shuttle vector reads exactly like this
    /// and is the reason half of molecular biology works.
    Unsaid,
    /// The nearest upstream promoter has another gene of the same direction
    /// between it and this part.
    Behind { promoter: String, gene: String },
    /// The annotated start is not a codon translation can begin at.
    NoStart { codon: String },
    /// The feature's length is not a whole number of codons.
    Ragged { len: usize },
    /// A stop codon inside the part, in the part's own frame.
    InternalStop { at: usize, codon: usize, of: usize },
    /// The part does not end in a stop codon and nothing follows it: its
    /// protein reads on into whatever is next.
    ReadsOn,
    /// A fusion this molecule asked for that will not read as one protein.
    Broken(fusion::Fusion),
    /// An annotated RBS at a spacing that does not work.
    RbsSpacing { gap: usize },
}

impl Problem {
    /// Worst first. The certain ones — arithmetic on the bases — rank above
    /// the inferred ones, because "there is a stop codon at 412" is a fact
    /// and "nothing drives this" is a reading of the annotations.
    pub fn rank(&self) -> u8 {
        match self {
            Problem::NoStart { .. } => 0,
            Problem::InternalStop { .. } => 1,
            Problem::Broken(_) => 2,
            Problem::Ragged { .. } => 3,
            Problem::Undriven { .. } => 4,
            Problem::Behind { .. } => 5,
            Problem::RbsSpacing { .. } => 6,
            Problem::ReadsOn => 7,
            Problem::Unsaid => 8,
        }
    }

    /// Nothing useful comes out of the cell if this is true.
    pub fn fatal(&self) -> bool {
        matches!(
            self,
            Problem::NoStart { .. }
                | Problem::InternalStop { .. }
                | Problem::Undriven { .. }
                | Problem::Broken(_)
                | Problem::Ragged { .. }
        )
    }

    /// The sentence a person reads, 1-based as the app counts.
    pub fn line(&self) -> String {
        match self {
            Problem::Undriven { promoter, gap } => format!(
                "Nothing transcribes it: the only promoter near it is {promoter}, {gap} bases \
                 away on the other strand, reading straight over it. That is what a part \
                 cloned in the wrong way round looks like."
            ),
            Problem::Unsaid => {
                "Nothing upstream on this strand says what transcribes it, and nothing on the \
                 other strand points at it either — so this file does not say."
                    .into()
            }
            Problem::Behind { promoter, gene } => format!(
                "The nearest promoter upstream is {promoter}, and {gene} sits between the two — \
                 so that promoter drives {gene}, not this."
            ),
            Problem::NoStart { codon } => format!(
                "The annotated start is {codon}, which translation cannot begin at."
            ),
            Problem::Ragged { len } => format!(
                "{len} bases is not a whole number of codons, so the annotation and the reading \
                 frame disagree."
            ),
            Problem::InternalStop { at, codon, of } => format!(
                "A stop codon at {} ends the protein at residue {codon} of {of}.",
                at + 1
            ),
            Problem::ReadsOn => {
                "It does not end in a stop codon, so the protein reads on past it into whatever \
                 comes next."
                    .into()
            }
            Problem::Broken(f) => f.line(),
            Problem::RbsSpacing { gap } => format!(
                "The annotated ribosome binding site is {gap} bases from the start codon; a \
                 ribosome needs {} to {}.",
                RBS_SPACING.0, RBS_SPACING.1
            ),
        }
    }
}

/// The answer about one part.
#[derive(Debug, Clone, PartialEq)]
pub struct Expression {
    /// The part's label, or its kind when the file gave it none.
    pub name: String,
    /// `[start, end)` on the top strand, for selecting it.
    pub at: (usize, usize),
    pub strand: Strand,
    /// Residues the part codes for, as annotated.
    pub residues: usize,
    /// What is upstream, if anything on this strand is.
    pub driver: Option<Driver>,
    /// Worst first.
    pub problems: Vec<Problem>,
    /// The host the host-dependent rules were applied for, as a sentence
    /// names it.
    pub host: String,
}

impl Expression {
    /// Nothing will come out of the cell.
    pub fn dead(&self) -> bool {
        self.problems.iter().any(Problem::fatal)
    }

    pub fn clean(&self) -> bool {
        self.problems.is_empty()
    }

    /// The first sentence on its own.
    ///
    /// It names the promoter and the gap when there is one, because the gap is
    /// the evidence: a reader who can see "84 bases downstream of CMV
    /// promoter" can judge for themselves whether to believe the verdict, and
    /// one who is only told "it will express" cannot.
    pub fn verdict(&self) -> String {
        let driven = match &self.driver {
            Some(d) if d.behind.is_none() && d.gap == 0 => {
                format!(" immediately downstream of {}", d.label)
            }
            Some(d) if d.behind.is_none() => {
                format!(" {} bases downstream of {}", d.gap, d.label)
            }
            _ => String::new(),
        };
        if self.dead() {
            return format!("{} will not be made in {}.", self.name, self.host);
        }
        if self.clean() {
            return format!(
                "{} reads as {} residues{driven}, and nothing here stops it being made in {}.",
                self.name, self.residues, self.host
            );
        }
        format!(
            "{} reads as {} residues{driven}, with something worth looking at in {}.",
            self.name, self.residues, self.host
        )
    }

    /// The verdict, then a line per problem.
    pub fn lines(&self) -> Vec<String> {
        let mut out = vec![self.verdict()];
        out.extend(self.problems.iter().map(Problem::line));
        out
    }
}

/// Does this feature claim to be a promoter?
///
/// Both spellings, because the real files use both: NCBI moved promoters to
/// `regulatory` with a `/regulatory_class` in 2015 and that is what 35 of the
/// 37 promoters in the samples are, while the SnapGene-written vectors in
/// `tools/refs` use the bare `promoter` key.
pub fn is_promoter(f: &Feature) -> bool {
    f.kind.eq_ignore_ascii_case("promoter") || regulatory_class(f) == Some("promoter")
}

/// Does this feature claim to be a ribosome binding site? Both spellings
/// again: `RBS` as SnapGene writes it, `regulatory_class` as NCBI does.
pub fn is_rbs(f: &Feature) -> bool {
    f.kind.eq_ignore_ascii_case("RBS") || regulatory_class(f) == Some("ribosome_binding_site")
}

fn regulatory_class(f: &Feature) -> Option<&str> {
    if !f.kind.eq_ignore_ascii_case("regulatory") {
        return None;
    }
    f.qualifiers
        .iter()
        .find(|(k, _)| k.eq_ignore_ascii_case("regulatory_class"))
        .map(|(_, v)| v.trim())
}

fn is_cds(f: &Feature) -> bool {
    f.kind.eq_ignore_ascii_case("CDS")
}

fn name_of(f: &Feature) -> String {
    if f.label.trim().is_empty() { f.kind.clone() } else { f.label.trim().to_string() }
}

/// A promoter's name for a sentence.
///
/// Real files label a promoter with the gene it serves and nothing else —
/// pGEX-4T-1's `bla` promoter carries `/gene="bla"` and no label — so the
/// first draft of this card said "bla reads as 287 residues 41 bases
/// downstream of bla" and, worse, "the nearest promoter upstream is bla, and
/// bla sits between the two". The word is added only when the label does not
/// already carry it.
fn promoter_name(f: &Feature) -> String {
    let n = name_of(f);
    if n.to_lowercase().contains("prom") { n } else { format!("the {n} promoter") }
}

/// Bases between `from`'s far side and `to`, going in `strand`'s own
/// direction; `None` when `from` is not upstream of `to` at all.
fn gap_upstream(p: &Plasmid, from: &Feature, to: &Feature, strand: Strand) -> Option<usize> {
    let (a, b) = match strand {
        Strand::Reverse => (to.end, from.start),
        _ => (from.end, to.start),
    };
    if a == b {
        return Some(0);
    }
    let gap = p.region_len(a, b);
    // region_len is 0 for a linear molecule read in the wrong order, which is
    // exactly the case where this feature is downstream rather than up.
    if gap == 0 { None } else { Some(gap) }
}

/// Does `other` lie between `prom` and `cds`, in reading order?
///
/// Measured on `other`'s own 5' end: a gene whose start codon falls in that
/// stretch is what the promoter reaches first. Only genes of the same
/// direction count — a convergent gene does not take a promoter away from
/// anything.
fn intervenes(p: &Plasmid, prom: &Feature, cds: &Feature, other: &Feature) -> bool {
    if other.strand != cds.strand || !is_cds(other) || other == cds {
        return false;
    }
    let Some(whole) = gap_upstream(p, prom, cds, cds.strand) else {
        return false;
    };
    match gap_upstream(p, prom, other, cds.strand) {
        Some(g) => g < whole,
        None => false,
    }
}

/// The promoter that drives this part, as far as the annotations say.
///
/// A promoter with a clear path wins over a nearer one with a gene in the
/// way, since the gene in the way is the reason the nearer one is not the
/// answer. With nothing clear, the nearest is reported *with* the gene named,
/// rather than withheld.
pub fn driver(p: &Plasmid, cds: &Feature) -> Option<Driver> {
    let mut best: Option<(bool, usize, Driver)> = None;
    for prom in p.features.iter().filter(|f| is_promoter(f)) {
        // A promoter the file gave no direction to is read as pointing either
        // way: claiming it points the way that suits us would be the one
        // place this module invented evidence.
        if prom.strand != cds.strand && prom.strand != Strand::None {
            continue;
        }
        let Some(gap) = gap_upstream(p, prom, cds, cds.strand) else { continue };
        let behind = p.features.iter().find(|o| intervenes(p, prom, cds, o)).map(name_of);
        let clear = behind.is_none();
        let d =
            Driver { label: promoter_name(prom), at: (prom.start, prom.end), gap, behind };
        let key = (!clear, gap);
        if best.as_ref().is_none_or(|(c, g, _)| key < (*c, *g)) {
            best = Some((!clear, gap, d));
        }
    }
    best.map(|(_, _, d)| d)
}

/// A promoter on the *other* strand whose transcription reads over this part,
/// with nothing of its own strand's coding in between: the evidence that
/// turns "nothing drives it" from a guess into the backwards insert.
///
/// It is the same search as [`driver`] with the strand turned over, so there
/// is no second rule and no distance cutoff here either — the intervening
/// gene does the work, which is why pBR322's P2 does not count as pointing at
/// `bla` on the other strand (`tet` is in the way) while a flipped insert
/// right behind a vector's promoter does.
pub fn facing(p: &Plasmid, cds: &Feature) -> Option<(String, usize)> {
    let other = match cds.strand {
        Strand::Reverse => Strand::Forward,
        _ => Strand::Reverse,
    };
    let mut best: Option<(usize, String)> = None;
    for prom in p.features.iter().filter(|f| is_promoter(f)) {
        if prom.strand != other && prom.strand != Strand::None {
            continue;
        }
        let Some(gap) = gap_upstream(p, prom, cds, other) else { continue };
        if p.features.iter().any(|o| {
            o.strand == other && is_cds(o) && {
                matches!(gap_upstream(p, prom, o, other), Some(g) if g < gap)
            }
        }) {
            continue;
        }
        if best.as_ref().is_none_or(|(g, _)| gap < *g) {
            best = Some((gap, promoter_name(prom)));
        }
    }
    best.map(|(g, n)| (n, g))
}

/// The `k` bases immediately 5' of where this part's reading begins, in
/// reading order. Only the tests need it — see
/// `an_annotated_rbs_is_measured_and_an_absent_one_is_not_invented`, which
/// uses it to hold the evidence for *not* searching for one.
#[cfg(test)]
fn upstream(p: &Plasmid, cds: &Feature, k: usize) -> Vec<u8> {
    let n = p.len();
    if n == 0 || k == 0 {
        return vec![];
    }
    match cds.strand {
        Strand::Reverse => {
            if !p.circular && cds.end + k > n {
                return dna::revcomp(&p.subseq(cds.end.min(n), n));
            }
            dna::revcomp(&p.subseq(cds.end % n, (cds.end + k) % n))
        }
        _ => {
            if !p.circular && cds.start < k {
                return p.subseq(0, cds.start);
            }
            p.subseq((cds.start + n - k) % n, cds.start % n)
        }
    }
}

/// The host as a sentence reads it: "made in E. coli", but "made in a human
/// cell" rather than "made in Human".
fn in_host(host: &Host) -> String {
    match host.name {
        "Human" => "a human cell".into(),
        "CHO" => "a CHO cell".into(),
        "Insect (Sf9)" => "Sf9 cells".into(),
        "Yeast" => "yeast".into(),
        other => other.into(),
    }
}

/// Which codons this host's translation can begin at.
///
/// GTG and TTG are ordinary bacterial starts, not curiosities: `rop` on
/// pBR322 and `lacIq` on pGEX-4T-1 both begin GTG, and calling those broken
/// would be the fastest way to lose a user's trust in the whole card.
fn starts(host: &Host) -> &'static [&'static [u8]] {
    if host.prokaryote() { &[b"ATG", b"GTG", b"TTG"] } else { &[b"ATG"] }
}

/// Answer about the part you named. Always an answer, because you asked.
pub fn check(p: &Plasmid, cds: &Feature, host: &'static Host) -> Expression {
    let seq = p.feature_seq(cds);
    let offset = cds.codon_offset();
    let len = seq.len().saturating_sub(offset);
    let mut problems = vec![];

    // `/codon_start` other than 1 is the file saying this annotation does not
    // begin at a start codon — it is a fragment of a gene. Asking it for an
    // ATG, or for a ribosome's context, would be asking the wrong question.
    let whole_gene = offset == 0;

    if len >= 3 {
        if whole_gene && !starts(host).contains(&&seq[..3]) {
            problems.push(Problem::NoStart {
                codon: String::from_utf8_lossy(&seq[..3]).into_owned(),
            });
        }
        if !len.is_multiple_of(3) {
            problems.push(Problem::Ragged { len });
        }
    }

    let codons: Vec<&[u8; 3]> = seq[offset..].as_chunks::<3>().0.iter().collect();
    let at = p.feature_positions(cds);
    for (i, codon) in codons.iter().enumerate() {
        if dna::is_stop(*codon) {
            if i + 1 < codons.len() {
                problems.push(Problem::InternalStop {
                    at: at[offset + i * 3],
                    codon: i + 1,
                    of: codons.len(),
                });
            }
            break;
        }
    }

    let d = driver(p, cds);
    match &d {
        None => problems.push(match facing(p, cds) {
            Some((promoter, gap)) => Problem::Undriven { promoter, gap },
            None => Problem::Unsaid,
        }),
        Some(d) => {
            if let Some(gene) = &d.behind {
                problems.push(Problem::Behind {
                    promoter: d.label.clone(),
                    gene: gene.clone(),
                });
            }
        }
    }

    // A part that does not end in a stop is either a fusion somebody drew or
    // an annotation that runs off the end of its own gene. `fusion` already
    // knows which, and answers it; this module does not re-derive that.
    if !fusion::ends_in_stop(p, cds) {
        let i = p.features.iter().position(|f| f == cds);
        let next = i.and_then(|i| {
            fusion::candidates(p).into_iter().find(|&(up, _)| up == i).map(|(_, down)| down)
        });
        match next {
            Some(down) => {
                if let Some(f) = fusion::check(p, cds, &p.features[down]).filter(|f| !f.works())
                {
                    problems.push(Problem::Broken(f));
                }
            }
            None => problems.push(Problem::ReadsOn),
        }
    }

    if let Some(gap) = rbs_gap(p, cds)
        .filter(|_| host.prokaryote())
        .filter(|g| !(RBS_SPACING.0..=RBS_SPACING.1).contains(g))
    {
        problems.push(Problem::RbsSpacing { gap });
    }

    problems.sort_by_key(|a| a.rank());
    Expression {
        name: name_of(cds),
        at: (cds.start, cds.end),
        strand: cds.strand,
        residues: len / 3,
        driver: d,
        problems,
        host: in_host(host),
    }
}

/// Bases between the nearest annotated RBS upstream and the start codon.
fn rbs_gap(p: &Plasmid, cds: &Feature) -> Option<usize> {
    p.features
        .iter()
        .filter(|f| is_rbs(f))
        .filter_map(|f| gap_upstream(p, f, cds, cds.strand))
        .filter(|&g| g <= RBS_WINDOW)
        .min()
}

/// Every part of this molecule, worst first.
///
/// Empty when the molecule annotates no promoter at all: see the module
/// header for why silence is the right answer there and a complaint is not.
pub fn survey(p: &Plasmid, host: &'static Host) -> Vec<Expression> {
    if !p.features.iter().any(is_promoter) {
        return vec![];
    }
    let mut out: Vec<Expression> = p
        .features
        .iter()
        .filter(|f| is_cds(f) && f.strand != Strand::None)
        .map(|f| check(p, f, host))
        .collect();
    out.sort_by_key(|e| {
        (
            !e.dead(),
            e.clean(),
            e.problems.first().map(Problem::rank).unwrap_or(u8::MAX),
            e.at.0,
        )
    });
    out
}

/// The one sentence over a whole molecule, for the card's heading.
pub fn headline(all: &[Expression]) -> String {
    if all.is_empty() {
        return "Nothing here says what is meant to be expressed.".into();
    }
    let dead = all.iter().filter(|e| e.dead()).count();
    let clean = all.iter().filter(|e| e.clean()).count();
    match (dead, all.len()) {
        (0, n) if clean == n => format!(
            "All {n} coding {} would be made.",
            if n == 1 { "part" } else { "parts" }
        ),
        (0, n) => format!(
            "{clean} of {n} coding parts are clean; the rest have something to look at."
        ),
        (d, n) if d == n => format!(
            "{} of this molecule's coding {} would be made.",
            if n == 1 { "None" } else { "Nothing" },
            if n == 1 { "part" } else { "parts" }
        ),
        (d, n) => format!("{d} of {n} coding parts would not be made."),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(name: &str) -> Plasmid {
        let path = format!("../samples/{name}");
        let data = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
        Plasmid::parse(&data, name).unwrap()
    }

    fn find<'a>(p: &'a Plasmid, label: &str) -> &'a Feature {
        p.features
            .iter()
            .find(|f| is_cds(f) && f.label.contains(label))
            .unwrap_or_else(|| panic!("no CDS labelled {label}"))
    }

    fn ecoli() -> &'static Host {
        Host::ecoli()
    }

    fn human() -> &'static Host {
        Host::by_name("Human").unwrap()
    }

    /// The claim: a real expression vector's own gene comes back clean, and
    /// the promoter it names is the one on the label. If this ever fails the
    /// feature is worthless, whatever else passes.
    #[test]
    fn a_real_vectors_own_gene_is_driven_by_the_promoter_on_its_label() {
        let p = sample("pGEX-4T-1.gb");
        let gst = find(&p, "glutathione");
        let e = check(&p, gst, ecoli());
        let d = e.driver.as_ref().expect("tac promoter is upstream of GST");
        assert!(d.label.contains("tac"), "{}", d.label);
        assert_eq!(d.gap, 46, "bases 212..257 inclusive, between the two features");
        assert_eq!(d.behind, None);
        assert!(e.clean(), "{:?}", e.problems);
        assert!(e.verdict().contains("tac"), "{}", e.verdict());
    }

    /// The whole reason there is no distance cutoff: 638 bases across an IRES
    /// is a real driving relationship and 1,866 past another gene is not, and
    /// the only thing that tells them apart is the gene in between.
    #[test]
    fn distance_does_not_decide_it_the_gene_in_between_does() {
        let gfp = sample("p316-IRES-GFP.gb");
        let e = check(&gfp, find(&gfp, "GFP"), human());
        let d = e.driver.as_ref().expect("TDH3 promoter is upstream");
        assert!(d.gap > 600, "{} bases, across the IRES", d.gap);
        assert_eq!(d.behind, None, "nothing coding sits between TDH3 and the GFP");
        assert!(!e.dead(), "{:?}", e.problems);

        let bp = sample("pBR322.gb");
        let e = check(&bp, find(&bp, "ROP"), ecoli());
        let d = e.driver.as_ref().expect("P2 is upstream, 1866 bases away");
        assert_eq!(d.behind.as_deref(), Some("tet"), "tet is between P2 and rop");
        assert!(
            e.problems.iter().any(|q| matches!(q, Problem::Behind { .. })),
            "{:?}",
            e.problems
        );
    }

    /// Two real bacterial genes begin GTG. An ATG-only rule would call them
    /// broken, so the rule is the host's.
    #[test]
    fn gtg_starts_a_real_bacterial_gene_but_not_a_human_one() {
        let p = sample("pBR322.gb");
        let rop = find(&p, "ROP");
        assert_eq!(p.feature_seq(rop)[..3], *b"GTG");
        assert!(
            !check(&p, rop, ecoli()).problems.iter().any(|q| matches!(q, Problem::NoStart { .. })),
            "GTG is an ordinary start in E. coli"
        );
        let human = check(&p, rop, human());
        assert!(
            human.problems.iter().any(|q| matches!(q, Problem::NoStart { .. })),
            "{:?}",
            human.problems
        );
    }

    /// The commonest failure there is: the insert went in backwards.
    ///
    /// The fixture has to turn the **bases** over as well as the feature, and
    /// the first version of this test did not. Flipping only the annotation
    /// makes a different molecule — one whose start codon is the reverse
    /// complement of its old last codon — and the answer came back "no start
    /// codon", which is true of that molecule and is not the failure anybody
    /// means. A real backwards insert is a whole gene, intact, pointing the
    /// wrong way: nothing is wrong with it except that nothing transcribes it.
    #[test]
    fn an_insert_facing_the_wrong_way_is_undriven() {
        let mut p = sample("pGEX-4T-1.gb");
        let i = p.features.iter().position(|f| is_cds(f) && f.label.contains("glutathione")).unwrap();
        let before = check(&p, &p.features[i], ecoli());
        assert!(before.clean(), "{:?}", before.problems);

        let (s, e) = (p.features[i].start, p.features[i].end);
        let flipped = dna::revcomp(&p.seq[s..e]);
        p.seq[s..e].copy_from_slice(&flipped);
        p.features[i].strand = Strand::Reverse;
        assert_eq!(p.feature_seq(&p.features[i])[..3], *b"ATG", "the gene itself is intact");
        let after = check(&p, &p.features[i], ecoli());
        assert!(after.dead());
        let (prom, gap) = match after.problems.first() {
            Some(Problem::Undriven { promoter, gap }) => (promoter.clone(), *gap),
            other => panic!("{other:?}"),
        };
        assert!(prom.contains("tac"), "{prom}");
        assert_eq!(gap, 46, "the same 46 bases, now read the other way");
        assert!(after.verdict().contains("will not be made"), "{}", after.verdict());
        assert!(after.problems[0].line().contains("wrong way round"));
    }

    /// A frameshift is the other everyday one, and it has to be reported as a
    /// position in the molecule rather than a count of codons, because the
    /// position is what somebody selects and looks at.
    #[test]
    fn one_deleted_base_shifts_the_frame_into_a_stop() {
        let mut p = sample("pGEX-4T-1.gb");
        let gst = find(&p, "glutathione").clone();
        p.seq.remove(gst.start + 30);
        for f in p.features.iter_mut() {
            if f.end > gst.start + 30 {
                f.end -= 1;
            }
        }
        let e = check(&p, find(&p, "glutathione"), ecoli());
        let stop = e
            .problems
            .iter()
            .find_map(|q| match q {
                Problem::InternalStop { at, codon, .. } => Some((*at, *codon)),
                _ => None,
            })
            .expect("a frameshift hits a stop within a few dozen codons");
        assert!(stop.0 > gst.start && stop.0 < gst.end, "{} is inside the gene", stop.0);
        assert!(stop.1 < 80, "{} residues in, not at the far end", stop.1);
        assert!(e.dead());
    }

    /// The refusal that keeps the card off files that make no claim about
    /// expression — and the thing that turns it on.
    #[test]
    fn a_file_with_no_promoter_is_left_alone() {
        let bare = sample("pUC19.gb");
        assert!(!bare.features.iter().any(is_promoter), "pUC19.gb really has none");
        assert!(survey(&bare, ecoli()).is_empty());

        let vector = sample("pGEX-4T-1.gb");
        let all = survey(&vector, ecoli());
        assert_eq!(all.len(), 3, "GST, bla and lacIq");
        assert!(!headline(&all).is_empty());
    }

    /// Both spellings of a promoter, from two real files written by two
    /// different tools, so the reader cannot pass by agreeing with itself.
    #[test]
    fn promoters_are_read_in_both_spellings_real_files_use() {
        let ncbi = sample("pGEX-4T-1.gb");
        let n = ncbi.features.iter().filter(|f| is_promoter(f)).count();
        assert_eq!(n, 2, "regulatory + /regulatory_class=\"promoter\"");
        assert!(ncbi.features.iter().filter(|f| is_promoter(f)).all(|f| f.kind == "regulatory"));

        let data = std::fs::read("../tools/refs/pDestTol2pA2.gb").unwrap();
        let snap = Plasmid::parse(&data, "pDestTol2pA2.gb").unwrap();
        let m: Vec<&Feature> = snap.features.iter().filter(|f| is_promoter(f)).collect();
        assert!(!m.is_empty(), "the bare `promoter` key");
        assert!(m.iter().all(|f| f.kind == "promoter"));
    }

    /// An RBS is only ever spoken about when the file annotates one, and then
    /// only about its spacing. pBR322 annotates three; both the genes they
    /// belong to come back clean.
    #[test]
    fn an_annotated_rbs_is_measured_and_an_absent_one_is_not_invented() {
        let p = sample("pBR322.gb");
        assert_eq!(p.features.iter().filter(|f| is_rbs(f)).count(), 3);
        let rop = find(&p, "ROP");
        let gap = rbs_gap(&p, rop).expect("rop has an annotated RBS");
        assert!(
            (RBS_SPACING.0..=RBS_SPACING.1).contains(&gap),
            "{gap} bases is the real spacing"
        );

        // tet has no RBS annotated and no Shine-Dalgarno in its upstream
        // bases; a sequence search would flag it, and it is a real, expressed
        // gene. Silence is the answer.
        let tet = find(&p, "tet");
        let up = upstream(&p, tet, 20);
        assert!(
            !String::from_utf8_lossy(&up).contains("AGGA"),
            "no Shine-Dalgarno to find: {}",
            String::from_utf8_lossy(&up)
        );
        assert!(rbs_gap(&p, tet).is_none());
        assert!(!check(&p, tet, ecoli())
            .problems
            .iter()
            .any(|q| matches!(q, Problem::RbsSpacing { .. })));
    }

    /// **Why there is no Kozak check**, which there was until the output was
    /// read on real files.
    ///
    /// The rule was the one position the data seemed to support — a purine
    /// three bases before the start codon, true of six real eukaryotic CDSs on
    /// disk. The seventh is `NeoR/KanR` on pTS2-mCherry, which has a C there
    /// and is the marker those cells are *selected with*: it plainly works.
    /// A card that opens by doubting a working selection marker is a card
    /// people switch off, and the module already refuses sequence recognition
    /// for exactly this reason over the ribosome binding site. So the check is
    /// gone, and this test holds it gone: every real eukaryotic CDS in the
    /// samples, `NeoR` included, comes back with nothing said about its start
    /// context.
    #[test]
    fn no_real_eukaryotic_gene_is_doubted_for_its_start_context() {
        for (file, label) in [
            ("pTS2-mCherry.gb", "mCherry"),
            ("pTS2-mCherry.gb", "NeoR"),
            ("p316-IRES-GFP.gb", "GFP"),
            ("p316-IRES-GFP.gb", "URA3"),
            ("pLKO.1-puro.gb", "pac"),
            ("pCamH-UC9v3.gb", "SpCas9"),
            ("pCamH-UC9v3.gb", "HPT"),
        ] {
            let p = sample(file);
            let cds = find(&p, label);
            let e = check(&p, cds, human());
            assert!(e.clean(), "{file} {label}: {:?}", e.problems);
        }

        // The evidence, so that nobody re-adds the rule: NeoR really does
        // have a pyrimidine at -3, and it really is the working marker.
        let p = sample("pTS2-mCherry.gb");
        let neo = find(&p, "NeoR");
        assert_eq!(p.seq[neo.start - 3], b'C');
    }

    /// The tag question is `fusion`'s, and is asked rather than re-answered:
    /// a part that reads on into the next one is reported through it.
    #[test]
    fn a_part_reading_into_the_next_is_answered_by_fusion() {
        let mut p = sample("pGEX-4T-1.gb");
        let gst = find(&p, "glutathione").clone();
        // Drop GST's stop codon so it is a tag, and put an insert one base out
        // of frame behind it.
        let i = p.features.iter().position(|f| f == &gst).unwrap();
        p.features[i].end = gst.end - 3;
        let start = gst.end + 1; // one base of gap: out of frame by one
        p.features.push(Feature {
            kind: "CDS".into(),
            label: "insert".into(),
            start,
            end: start + 99,
            strand: Strand::Forward,
            qualifiers: vec![],
        });
        let e = check(&p, &p.features[i].clone(), ecoli());
        let broken = e
            .problems
            .iter()
            .find_map(|q| match q {
                Problem::Broken(f) => Some(f),
                _ => None,
            })
            .expect("out of frame with the insert behind it");
        assert_eq!(broken.shift, 1);
        assert!(e.dead());
        assert!(e.problems[0].line().contains("frame"), "{}", e.problems[0].line());
    }

    /// Worst first, and the molecule-wide sentence counts what it says it
    /// counts.
    #[test]
    fn the_survey_puts_the_dead_ones_first() {
        let mut p = sample("pGEX-4T-1.gb");
        let i = p.features.iter().position(|f| is_cds(f) && f.label.contains("bla")).unwrap();
        p.features[i].strand = Strand::Reverse;
        let all = survey(&p, ecoli());
        assert!(all[0].dead(), "{}", all[0].verdict());
        assert!(all[0].name.contains("bla"));
        assert!(all.iter().skip(1).all(|e| !e.dead()));
        assert!(headline(&all).starts_with("1 of 3"), "{}", headline(&all));
    }

    /// A gene through the origin is the case every coordinate bug hides in.
    #[test]
    fn a_gene_through_the_origin_finds_its_promoter() {
        let mut p = sample("pGEX-4T-1.gb");
        let n = p.len();
        // Rotate the molecule so that GST straddles the origin.
        let gst = find(&p, "glutathione").clone();
        let cut = gst.start + 300;
        p.seq.rotate_left(cut);
        for f in p.features.iter_mut() {
            f.start = (f.start + n - cut) % n;
            f.end = (f.end + n - cut) % n;
        }
        let e = check(&p, find(&p, "glutathione"), ecoli());
        let d = e.driver.as_ref().expect("the tac promoter is still upstream");
        assert_eq!(d.gap, 46, "the gap does not change when the origin moves");
        assert!(e.clean(), "{:?}", e.problems);
    }
}

/// Reading the answers as sentences, on real files, because every bug this
/// module had that the assertions above could not see was a sentence that was
/// individually true and collectively wrong.
#[cfg(test)]
mod reads_as_english {
    use super::*;
    use crate::dna::Host;

    fn sample(name: &str) -> Plasmid {
        let data = std::fs::read(format!("../samples/{name}")).unwrap();
        Plasmid::parse(&data, name).unwrap()
    }

    /// The sentences that carry the whole feature, asserted whole rather than
    /// in pieces: a card made of individually true clauses can still say
    /// something false, which is how "0 bases downstream of AmpR promoter"
    /// and "the nearest promoter upstream is bla, and bla sits between the
    /// two" both got written.
    #[test]
    fn the_sentences_read_as_english() {
        let p = sample("pGEX-4T-1.gb");
        let all = survey(&p, Host::ecoli());
        let gst = all.iter().find(|e| e.name.contains("glutathione")).unwrap();
        assert_eq!(
            gst.verdict(),
            "glutathione S-transferase reads as 240 residues 46 bases downstream of the tac promoter, and nothing here stops it being made in E. coli."
        );
        let laci = all.iter().find(|e| e.name.contains("lacIq")).unwrap();
        assert_eq!(
            laci.problems[0].line(),
            "The nearest promoter upstream is the bla promoter, and bla sits between the two — so that promoter drives bla, not this."
        );

        let lko = sample("pLKO.1-puro.gb");
        let bla = survey(&lko, Host::ecoli())
            .into_iter()
            .find(|e| e.name.contains("blaTEM"))
            .unwrap();
        assert!(
            bla.verdict().contains("immediately downstream of AmpR promoter"),
            "{}",
            bla.verdict()
        );

        let human = Host::by_name("Human").unwrap();
        let ts2 = sample("pTS2-mCherry.gb");
        assert_eq!(
            survey(&ts2, human)
                .iter()
                .find(|e| e.name.contains("mCherry"))
                .unwrap()
                .verdict(),
            "mCherry reads as 237 residues 83 bases downstream of CMV promoter, and nothing here stops it being made in a human cell."
        );

        // A phage genome annotating only a terminator says nothing at all.
        let phage = sample("M13KO7.gb");
        assert!(survey(&phage, Host::ecoli()).is_empty());
        assert_eq!(headline(&[]), "Nothing here says what is meant to be expressed.");
    }

    #[test]
    fn print_them() {
        for (file, host) in [
            ("pGEX-4T-1.gb", "E. coli"),
            ("pBR322.gb", "E. coli"),
            ("pTS2-mCherry.gb", "Human"),
            ("pLKO.1-puro.gb", "Human"),
            ("p316-IRES-GFP.gb", "Yeast"),
            ("pCamH-UC9v3.gb", "Arabidopsis"),
            ("M13KO7.gb", "E. coli"),
        ] {
            let p = sample(file);
            let h = Host::by_name(host).unwrap();
            let all = survey(&p, h);
            println!("\n=== {file} in {host}\n{}", headline(&all));
            for e in &all {
                for l in e.lines() {
                    println!("  {l}");
                }
            }
        }
    }
}
