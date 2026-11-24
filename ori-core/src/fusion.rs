//! Will these two parts read as one protein?
//!
//! The question a tagged construct lives or dies on, and the one a map does
//! not answer. A vector carries a His tag, or GFP, or a signal peptide; an
//! insert goes in behind it; and whether the finished plasmid makes the fusion
//! somebody designed comes down to two things a picture cannot show:
//!
//! - **Frame.** The bases between the two parts have to be a whole number of
//!   codons. One base out and the tag is followed by nonsense until the first
//!   stop the wrong frame happens to hit — usually within thirty residues, so
//!   the protein is not merely wrong but absent. A restriction site added to a
//!   primer is three, four or six bases, and a six-base site is the only one of
//!   those that keeps frame.
//! - **A stop codon in the way.** In frame and still dead: an insert amplified
//!   with its native stop codon, cloned in front of a C-terminal tag, makes
//!   exactly the protein you asked for and none of the tag. Every base is
//!   right, the map looks right, and the western is blank.
//!
//! Both are arithmetic on the annotations the file already carries, which is
//! why this module needs no database and no new sequence data: the parts are
//! the CDS features, and the answer is a translation.
//!
//! **What it refuses to do is guess what you meant to fuse.** Two CDS features
//! on the same strand are usually two proteins — a resistance marker and a
//! reporter are not a failed fusion, and reporting them as one would bury the
//! real answer in noise. So there are two ways in:
//!
//! - [`check`] answers about a pair *you* name. Always an answer, never a
//!   guess, because you did the naming.
//! - [`candidates`] offers the pairs where the file itself says a fusion was
//!   intended: close together, same strand, and **the upstream part does not
//!   end in a stop codon**. A CDS annotated with its terminator is a finished
//!   protein and says so; one without is a part, and a part in front of
//!   another part is a fusion somebody drew on purpose.
//!
//! That second rule is the whole discrimination, and it is the file's own
//! statement rather than ours. It has one blind spot, named rather than
//! papered over: an insert that *does* carry its stop codon in front of a tag
//! is the second failure above, and the file cannot tell us whether that stop
//! is deliberate. [`check`] says so when asked; [`candidates`] does not raise
//! it, because the same evidence describes every ordinary pair of genes.

use crate::dna;
use crate::plasmid::{Feature, Plasmid, Strand};

/// How far apart two parts can be and still be offered as a fusion by
/// [`candidates`]: 30 bases, ten codons.
///
/// A linker is a few residues — a Gly-Ser stretch, a protease site, the scar
/// a restriction site leaves. Anything further apart is two things that happen
/// to be near each other, and the cost of guessing wrong is an alarm about a
/// protein nobody was trying to make.
pub const MAX_GAP: usize = 30;

/// What stands between the two parts, and what to do about it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fix {
    /// The frame is out by 1 or 2 bases: add this many to the junction.
    ///
    /// Adding is the safer of the two directions — it cannot remove a base
    /// something else depends on — and 3 minus the shift is always 1 or 2.
    Add(usize),
    /// The same shift read the other way: remove this many bases instead.
    Remove(usize),
    /// A stop codon ends the protein at this top-strand position, before the
    /// downstream part is reached.
    DropStop(usize),
}

/// The answer about one ordered pair of parts.
#[derive(Debug, Clone, PartialEq)]
pub struct Fusion {
    /// The part translated first, by name.
    pub up: String,
    /// The part meant to follow it.
    pub down: String,
    /// Bases between the two, which are translated as part of the fusion.
    pub gap: usize,
    /// How far out of frame the downstream part is: 0, 1 or 2.
    pub shift: usize,
    /// The protein the molecule makes from the upstream part's first codon,
    /// stopping at the first stop codon in the reading frame.
    pub protein: String,
    /// Top-strand position of the first base of the first stop codon reached,
    /// if one is reached at all.
    pub stop: Option<usize>,
    /// Whether that stop codon is inside the upstream part itself — its own
    /// terminator rather than something in the junction.
    ///
    /// Worth its own flag because it changes which answer is the true one. A
    /// stop in the gap or in the downstream part may be an artefact of a wrong
    /// frame; a stop inside the upstream part is in the frame we are reading
    /// by definition, so it is real, and it is in the way of everything after
    /// it. Nothing done to the junction will help while it is there.
    pub terminator: bool,
    /// Residues of the fusion before the downstream part begins, so a linker
    /// between the two is counted here rather than with what follows it.
    pub up_residues: usize,
    /// Residues of the downstream part that are translated. Zero when the
    /// protein never gets there.
    pub down_residues: usize,
    /// Residues the downstream part would contribute if it were reached whole.
    pub down_whole: usize,
}

impl Fusion {
    /// Does this make the protein somebody was drawing?
    ///
    /// In frame, and the translation reaches the end of the downstream part.
    /// "Reaches it at all" is not enough: a stop two residues into a tag is
    /// still a dead tag.
    pub fn works(&self) -> bool {
        self.shift == 0 && self.down_residues == self.down_whole && self.down_whole > 0
    }

    /// The one thing to change, or `None` when nothing needs changing.
    ///
    /// The frame comes first when both are wrong: a stop codon found in the
    /// wrong frame is an accident of that frame, and saying "remove the stop
    /// at 812" about a codon that will not exist once the frame is fixed
    /// would send somebody to edit the wrong base.
    pub fn fix(&self) -> Option<Fix> {
        // Before the frame: the upstream part's own terminator is in the way
        // of everything, and it is real whatever the frame is.
        if let (true, Some(at)) = (self.terminator, self.stop) {
            return Some(Fix::DropStop(at));
        }
        if self.shift != 0 {
            return Some(Fix::Add(3 - self.shift));
        }
        match self.stop {
            Some(at) if self.down_residues < self.down_whole => Some(Fix::DropStop(at)),
            _ => None,
        }
    }

    /// The same shift expressed as bases to remove rather than to add.
    pub fn other_way(&self) -> Option<Fix> {
        (self.shift != 0).then_some(Fix::Remove(self.shift))
    }

    /// The protein either side of the junction: up to `flank` residues of
    /// what comes before the downstream part, a `|`, and up to `flank` after,
    /// with an ellipsis where it has been cut.
    ///
    /// This is the thing a person actually checks, and a whole fusion protein
    /// is hundreds of residues of which all but a dozen are beside the point.
    /// Out of frame the residues after the bar are the wrong frame's own,
    /// which is the claim made visible rather than asserted.
    pub fn junction(&self, flank: usize) -> String {
        let (before, after) = self.protein.split_at(self.up_residues.min(self.protein.len()));
        let (a, b) = (&before[before.len() - flank.min(before.len())..], &after[..flank.min(after.len())]);
        format!(
            "{}{a}|{b}{}",
            if before.len() > flank { "\u{2026}" } else { "" },
            if after.len() > flank { "\u{2026}" } else { "" }
        )
    }

    /// The answer in a sentence, for a panel or a test to read.
    pub fn line(&self) -> String {
        // Two parts a long way apart are usually not a junction at all, and
        // "add one base at the junction" is daft advice about a gap of six
        // hundred bases. Said once, at the end, whatever the verdict was: the
        // arithmetic above is still right, and this is what makes it useful.
        let far = if self.gap > MAX_GAP {
            format!(
                " They are {} bases apart, which is no linker — check these are the two parts you meant.",
                self.gap
            )
        } else {
            String::new()
        };
        self.verdict() + &far
    }

    /// The verdict itself, without the remark about distance.
    fn verdict(&self) -> String {
        let (up, down) = (&self.up, &self.down);
        if self.terminator {
            let at = self.stop.map(|a| a + 1).unwrap_or(0);
            return format!(
                "{up} ends in its own stop codon, at {at}: this file says it is a finished \
                 protein, so nothing after it is translated. Remove that stop codon to read \
                 into {down}."
            );
        }
        if self.shift != 0 {
            let add = 3 - self.shift;
            // How far the wrong frame gets before it hits a stop. Counted
            // past the end of the upstream part, because the residues before
            // that are the ones somebody designed and are still right — a
            // total would read as if the nonsense were the whole protein.
            let past = self.protein.len().saturating_sub(self.up_residues);
            // A wrong frame usually hits a stop within a few codons, which is
            // why one base costs the whole protein. Usually, not always: a
            // stretch can be stop-free in more than one frame, and then the
            // translation reads straight through and makes a protein that is
            // simply not the one drawn. Saying it "stops" there would be
            // inventing a stop codon.
            let ends = match (self.stop, past) {
                (None, _) => format!(
                    "the protein reads straight through {down} in the wrong frame, so none of \
                     {down}'s own codons are made"
                ),
                (Some(_), 0) => format!("the protein runs into the wrong frame and stops at the end of {up}"),
                (Some(_), n) => format!(
                    "the protein runs into the wrong frame and stops {n} residue{} past the end of {up}",
                    plural(n)
                ),
            };
            return format!(
                "{down} is {} base{} out of frame with {up}: {ends}. Add {add} base{} at the \
                 junction, or remove {}.",
                self.shift,
                plural(self.shift),
                plural(add),
                self.shift
            );
        }
        if self.down_residues == 0 {
            return match self.stop {
                Some(at) => format!(
                    "{up} is in frame with {down}, but a stop codon at {} ends the protein first, \
                     so none of {down} is translated. Remove that stop codon to make the fusion.",
                    at + 1
                ),
                None => format!("{up} is in frame with {down}, and nothing of {down} is translated."),
            };
        }
        if self.down_residues < self.down_whole {
            let at = self.stop.map(|a| a + 1).unwrap_or(0);
            return format!(
                "{up} reads into {down} in frame, then a stop codon at {at} cuts it short: {} of \
                 {} residues of {down}. Remove that stop codon.",
                self.down_residues, self.down_whole
            );
        }
        let gap = if self.gap == 0 {
            "they join directly".to_string()
        } else {
            format!("{} base{} between them, {} codon{}", self.gap, plural(self.gap), self.gap / 3, plural(self.gap / 3))
        };
        format!(
            "{up} and {down} read as one protein of {} residues ({} then {}); {gap}.",
            self.protein.len(),
            self.up_residues,
            self.down_residues
        )
    }
}

fn plural(n: usize) -> &'static str {
    if n == 1 { "" } else { "s" }
}

/// The span of molecule a fusion is read from, as a feature so that
/// [`Plasmid::feature_seq`] and [`Plasmid::feature_positions`] handle the
/// strand and the origin.
///
/// On the forward strand that is the upstream part's start to the downstream
/// part's end. On the reverse strand the upstream part is the one with the
/// *higher* coordinates, so the span is the downstream start to the upstream
/// end, read the other way — which is the same sentence with the two swapped,
/// and the reason this is one function rather than two branches at every use.
fn span(up: &Feature, down: &Feature) -> Feature {
    let (start, end) = match up.strand {
        Strand::Reverse => (down.start, up.end),
        _ => (up.start, down.end),
    };
    Feature { kind: "CDS".into(), label: String::new(), start, end, strand: up.strand, qualifiers: vec![] }
}

/// Bases between the end of `up` and the start of `down`, in reading order.
///
/// The two abutting is a gap of nothing, which has to be said here because
/// [`Plasmid::region_len`] says otherwise: on a circle a region that starts
/// where it ends is the whole molecule, which is right for a feature that goes
/// all the way round and wrong for a junction. One part ending exactly where
/// the next begins is the commonest junction there is.
fn gap_between(p: &Plasmid, up: &Feature, down: &Feature) -> usize {
    let (from, to) = match up.strand {
        Strand::Reverse => (down.end, up.start),
        _ => (up.end, down.start),
    };
    if from == to { 0 } else { p.region_len(from, to) }
}

/// Answer about the pair you named: `up` is translated first, `down` follows.
///
/// `None` when the two cannot be a fusion at all — different strands, or one
/// of them too short to hold a codon — rather than an answer about a reading
/// frame that does not exist.
pub fn check(p: &Plasmid, up: &Feature, down: &Feature) -> Option<Fusion> {
    if up.strand != down.strand || up.strand == Strand::None {
        return None;
    }
    let offset = up.codon_offset();
    let up_len = p.region_len(up.start, up.end);
    let down_len = p.region_len(down.start, down.end);
    if up_len <= offset + 2 || down_len < 3 {
        return None;
    }
    let gap = gap_between(p, up, down);

    let sp = span(up, down);
    let seq = p.feature_seq(&sp);
    let at = p.feature_positions(&sp);
    if seq.len() <= offset {
        return None;
    }
    let seq = &seq[offset..];
    let at = &at[offset..];

    // Where the downstream part's own first codon begins, counted from the
    // frame's first base. Its own `codon_start` is part of that: if the file
    // says its codons begin a base in, being in frame means agreeing with it.
    let before_down = up_len - offset + gap + down.codon_offset();
    let shift = before_down % 3;

    let mut protein = String::new();
    let mut stop = None;
    let mut terminator = false;
    for (i, codon) in seq.as_chunks::<3>().0.iter().enumerate() {
        if dna::is_stop(codon) {
            stop = Some(at[i * 3]);
            terminator = i * 3 + 3 <= up_len - offset;
            break;
        }
        protein.push(dna::translate_codon(codon) as char);
    }

    // Residues before the downstream part, and the ones inside it. Out of
    // frame, "inside it" is not a meaningful count — the codons there are not
    // its codons — so it is reported as nothing reached, which is also what
    // the protein is.
    let up_residues = (before_down / 3).min(protein.len());
    let down_whole = (down_len - down.codon_offset()) / 3;
    let down_residues = if shift == 0 { protein.len().saturating_sub(up_residues) } else { 0 };

    Some(Fusion {
        up: name_of(up),
        down: name_of(down),
        gap,
        shift,
        protein,
        stop,
        terminator,
        up_residues,
        down_residues: down_residues.min(down_whole),
        down_whole,
    })
}

/// A feature's name for a sentence: its label, or its kind when it has none.
fn name_of(f: &Feature) -> String {
    if f.label.trim().is_empty() { f.kind.clone() } else { f.label.trim().to_string() }
}

/// Does this feature's last codon stop the protein?
///
/// A CDS annotated with its terminator is a finished protein saying so. The
/// check is on the feature's own last three bases in its own frame, so a
/// reverse-strand CDS is read the way it is translated.
pub fn ends_in_stop(p: &Plasmid, f: &Feature) -> bool {
    let seq = p.feature_seq(f);
    let offset = f.codon_offset();
    if seq.len() < offset + 3 {
        return false;
    }
    let whole = (seq.len() - offset) / 3 * 3;
    dna::is_stop(&seq[offset + whole - 3..offset + whole])
}

/// The pairs of parts this molecule says were meant to be one protein.
///
/// Indices into `p.features`, upstream first. A pair is offered when the two
/// are CDS features on the same strand, within [`MAX_GAP`] of each other in
/// reading order, and the upstream one does not end in a stop codon — see the
/// module header for why that last one is the rule that does the work.
///
/// Sorted by how close the two are, so the tightest junction — the one most
/// likely to be the designed one — comes first.
pub fn candidates(p: &Plasmid) -> Vec<(usize, usize)> {
    let coding: Vec<usize> = (0..p.features.len())
        .filter(|&i| p.features[i].kind.eq_ignore_ascii_case("CDS"))
        .filter(|&i| p.features[i].strand != Strand::None)
        .collect();

    let mut out: Vec<(usize, usize, usize)> = vec![];
    for &i in &coding {
        for &j in &coding {
            if i == j || p.features[i].strand != p.features[j].strand {
                continue;
            }
            let (up, down) = (&p.features[i], &p.features[j]);
            let gap = gap_between(p, up, down);
            // Overlapping parts read as a wrap all the way round a circle,
            // which is not a junction; and a part cannot follow itself.
            if gap > MAX_GAP || gap + p.region_len(down.start, down.end) > p.len() {
                continue;
            }
            if ends_in_stop(p, up) {
                continue;
            }
            out.push((gap, i, j));
        }
    }
    out.sort();
    out.into_iter().map(|(_, i, j)| (i, j)).collect()
}

/// Every fusion this molecule says was intended, answered.
pub fn fusions(p: &Plasmid) -> Vec<Fusion> {
    candidates(p)
        .into_iter()
        .filter_map(|(i, j)| check(p, &p.features[i], &p.features[j]))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plasmid built base by base, so every number in the tests below is a
    /// number somebody chose rather than one found in a file.
    ///
    /// The backbone on the end is not decoration. Without it the molecule is
    /// nothing but the two parts, and on a circle each then abuts the other —
    /// the tag follows the insert as truly as the insert follows the tag — so
    /// a fixture with no backbone makes every pair a candidate in both
    /// directions and hides whether the real thing works. A plasmid has a
    /// backbone; the fixture has one too.
    pub(super) fn made(parts: &[(&str, &str)]) -> Plasmid {
        let mut seq = vec![];
        let mut features = vec![];
        for (label, bases) in parts {
            let start = seq.len();
            seq.extend_from_slice(bases.as_bytes());
            if !label.is_empty() {
                features.push(Feature {
                    kind: "CDS".into(),
                    label: (*label).into(),
                    start,
                    end: seq.len(),
                    strand: Strand::Forward,
                    qualifiers: vec![],
                });
            }
        }
        seq.extend_from_slice(&b"GGCATTCAGA".repeat(30)); // 300 bases of backbone
        let mut p = Plasmid::from_fasta(format!(">made\n{}\n", String::from_utf8(seq).unwrap()).as_bytes(), "made")
            .unwrap();
        p.circular = true;
        p.features = features;
        p
    }

    /// A His tag and an insert, joined the way they are meant to be.
    pub(super) const HIS: &str = "ATGCATCATCATCATCATCAT"; // M H H H H H H, 21 bases
    pub(super) const INSERT: &str = "GGTGAAGCTGCAGCTAAATTCGAACGT"; // G E A A A K F E R, 27 bases

    #[test]
    fn a_tag_in_frame_reads_as_one_protein() {
        let p = made(&[("6xHis", HIS), ("insert", INSERT)]);
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert!(f.works(), "{f:?}");
        assert_eq!(f.shift, 0);
        assert_eq!(f.gap, 0);
        assert_eq!(f.protein, "MHHHHHHGEAAAKFER");
        assert_eq!((f.up_residues, f.down_residues, f.down_whole), (7, 9, 9));
        assert_eq!(f.fix(), None);
        assert_eq!(
            f.line(),
            "6xHis and insert read as one protein of 16 residues (7 then 9); they join directly."
        );
    }

    /// The everyday disaster: a primer carried a four-base site, so the
    /// junction is one base out and the tag is followed by a frame nobody
    /// designed.
    #[test]
    fn one_base_out_is_the_whole_protein_lost() {
        let p = made(&[("6xHis", HIS), ("", "G"), ("insert", INSERT)]);
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert!(!f.works());
        assert_eq!(f.shift, 1);
        assert_eq!(f.gap, 1);
        assert_eq!(f.fix(), Some(Fix::Add(2)));
        assert_eq!(f.other_way(), Some(Fix::Remove(1)));
        // Nothing of the downstream part is claimed as translated, because in
        // the wrong frame none of its codons are its codons.
        assert_eq!(f.down_residues, 0);
        assert!(f.line().contains("1 base out of frame"), "{}", f.line());
        assert!(f.line().contains("Add 2 bases at the junction, or remove 1"), "{}", f.line());
        // The residue count is past the end of the tag, not the whole protein:
        // the tag's own seven residues are still right.
        assert!(f.line().contains("stops 1 residue past the end of 6xHis"), "{}", f.line());
    }

    /// Six bases keep frame and three do; four and five do not. This is the
    /// arithmetic a restriction site in a primer runs into, and the reason a
    /// six-cutter is the forgiving choice.
    #[test]
    fn a_junction_keeps_frame_when_it_is_a_whole_number_of_codons() {
        for extra in 0..7 {
            let filler = "G".repeat(extra);
            let p = made(&[("tag", HIS), ("", &filler), ("insert", INSERT)]);
            let f = check(&p, &p.features[0], &p.features[1]).unwrap();
            assert_eq!(f.shift, extra % 3, "{extra} bases between");
            assert_eq!(f.works(), extra % 3 == 0, "{extra} bases between");
            assert_eq!(f.gap, extra);
        }
    }

    /// In frame, every base right, and the protein still absent: the insert
    /// was amplified with its own stop codon and a C-terminal tag follows it.
    #[test]
    fn a_stop_codon_in_the_way_is_in_frame_and_still_dead() {
        let p = made(&[("insert", INSERT), ("", "TAA"), ("6xHis", "CATCATCATCATCATCAT")]);
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert_eq!(f.shift, 0, "the frame is right, which is what makes this one nasty");
        assert!(!f.works());
        assert_eq!(f.down_residues, 0);
        assert_eq!(f.down_whole, 6);
        assert_eq!(f.stop, Some(INSERT.len()));
        assert_eq!(f.fix(), Some(Fix::DropStop(INSERT.len())));
        let line = f.line();
        assert!(line.contains("in frame"), "{line}");
        assert!(line.contains(&format!("stop codon at {}", INSERT.len() + 1)), "{line}");
        assert!(line.contains("none of 6xHis is translated"), "{line}");
    }

    /// A stop *inside* the downstream part: some of the tag is made and the
    /// rest is not, which is worth a different sentence from none of it.
    #[test]
    fn a_stop_part_way_through_is_counted_as_part_way() {
        let p = made(&[("insert", INSERT), ("tag", "CATCATTAACATCAT")]);
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert_eq!(f.shift, 0);
        assert!(!f.works());
        assert_eq!((f.down_residues, f.down_whole), (2, 5));
        assert!(f.line().contains("2 of 5 residues of tag"), "{}", f.line());
    }

    /// The frame is answered before the stop codon. A stop found in the wrong
    /// frame is an accident of that frame: it will not be there once the frame
    /// is fixed, so naming it would send somebody to edit a base that is not
    /// the problem.
    #[test]
    fn the_frame_is_the_answer_even_when_a_stop_is_also_there() {
        let p = made(&[("tag", HIS), ("", "G"), ("insert", "TAAGGTGAAGCT")]);
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert_eq!(f.shift, 1);
        assert_eq!(f.fix(), Some(Fix::Add(2)));
        // It may say the protein stops; it may not point at a stop codon to
        // remove, because that codon is an artefact of the wrong frame.
        assert!(!f.line().contains("stop codon"), "{}", f.line());
        assert!(f.stop.is_some(), "there is one there, it is just not the answer");
    }

    /// Two genes, not a fusion. A CDS annotated with its terminator is a
    /// finished protein, and offering it as a broken fusion would bury every
    /// real answer in noise — a plasmid has a resistance marker on it whatever
    /// else is going on.
    #[test]
    fn a_part_that_ends_in_a_stop_is_not_offered_as_a_fusion() {
        let p = made(&[("AmpR", "ATGGGTGAAGCTTAA"), ("", "GGC"), ("lacZ", "ATGGGTGAAGCTTAA")]);
        assert!(ends_in_stop(&p, &p.features[0]));
        assert!(candidates(&p).is_empty(), "{:?}", candidates(&p));
        assert!(fusions(&p).is_empty());
        // And asked directly, it still answers — the refusal is about
        // guessing, not about knowing.
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert_eq!(f.down_residues, 0);
        assert!(f.line().contains("stop codon"), "{}", f.line());
    }

    /// A part without a terminator in front of another part is a fusion
    /// somebody drew, and is offered without being asked.
    #[test]
    fn a_part_with_no_terminator_is_offered() {
        let p = made(&[("6xHis", HIS), ("", "GGC"), ("insert", INSERT)]);
        assert!(!ends_in_stop(&p, &p.features[0]));
        assert_eq!(candidates(&p), vec![(0, 1)]);
        let all = fusions(&p);
        assert_eq!(all.len(), 1);
        assert!(all[0].works());
        assert!(all[0].line().contains("3 bases between them, 1 codon"), "{}", all[0].line());
    }

    /// Far apart is two things that happen to be near each other. The cost of
    /// guessing otherwise is an alarm about a protein nobody was making.
    #[test]
    fn beyond_the_linker_distance_nothing_is_offered() {
        let filler = "GGCA".repeat(10); // 40 bases, past MAX_GAP
        let p = made(&[("tag", HIS), ("", &filler), ("insert", INSERT)]);
        assert!(candidates(&p).is_empty());
        // Still answerable when asked, and out of frame: 40 is not a multiple
        // of three.
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert_eq!(f.gap, 40);
        assert_eq!(f.shift, 1);
    }

    /// The same junction on the other strand, which is the same arithmetic
    /// with the two parts swapped — and the place a sign error would hide.
    #[test]
    fn the_reverse_strand_reads_the_other_way() {
        let fwd = made(&[("6xHis", HIS), ("", "GGC"), ("insert", INSERT)]);
        let bases = String::from_utf8(dna::revcomp(&fwd.seq)).unwrap();
        let n = bases.len();
        let mut rev = Plasmid::from_fasta(format!(">rev\n{bases}\n").as_bytes(), "rev").unwrap();
        rev.circular = true;
        // Mirror each feature: a forward feature at [s, e) becomes a reverse
        // one at [n - e, n - s).
        rev.features = fwd
            .features
            .iter()
            .map(|f| Feature { start: n - f.end, end: n - f.start, strand: Strand::Reverse, ..f.clone() })
            .collect();

        let up = rev.features.iter().find(|f| f.label == "6xHis").unwrap();
        let down = rev.features.iter().find(|f| f.label == "insert").unwrap();
        let f = check(&rev, up, down).unwrap();
        let same = check(&fwd, &fwd.features[0], &fwd.features[1]).unwrap();
        assert_eq!(f.protein, same.protein);
        assert_eq!(f.shift, same.shift);
        assert_eq!(f.gap, same.gap);
        assert!(f.works());
        // And it is offered the same way, with the upstream part first in
        // reading order rather than in coordinate order.
        let cands = candidates(&rev);
        assert_eq!(cands.len(), 1);
        assert_eq!(rev.features[cands[0].0].label, "6xHis");
        assert!(rev.features[cands[0].0].start > rev.features[cands[0].1].start);
    }

    /// A junction through the origin of a circular plasmid. The parts are at
    /// the two ends of the sequence and the fusion runs across the join, which
    /// is a real layout — a plasmid has no first base — and the one case where
    /// slicing a region the obvious way gives a negative length.
    #[test]
    fn a_fusion_through_the_origin() {
        // The tag at the very end of the sequence, the insert at the very
        // start, and the backbone between them — so the fusion's junction is
        // the origin itself. Built here rather than through `made`, which puts
        // its backbone on the end.
        let bases = format!("{INSERT}{}{HIS}", "GGCATTCAGA".repeat(30));
        let mut p = Plasmid::from_fasta(format!(">origin\n{bases}\n").as_bytes(), "origin").unwrap();
        p.circular = true;
        let n = p.len();
        p.features = vec![
            Feature {
                kind: "CDS".into(),
                label: "6xHis".into(),
                start: n - HIS.len(),
                end: n,
                strand: Strand::Forward,
                qualifiers: vec![],
            },
            Feature {
                kind: "CDS".into(),
                label: "insert".into(),
                start: 0,
                end: INSERT.len(),
                strand: Strand::Forward,
                qualifiers: vec![],
            },
        ];
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert_eq!(f.gap, 0);
        assert_eq!(f.protein, "MHHHHHHGEAAAKFER");
        assert!(f.works());
        assert_eq!(candidates(&p), vec![(0, 1)]);
    }

    /// `codon_start` is part of the frame, not decoration. A part whose own
    /// codons begin one base in is in frame when the junction agrees with
    /// that, and the arithmetic has to use it at both ends.
    #[test]
    fn codon_start_counts_at_both_ends() {
        let p = {
            let mut p = made(&[("tag", &format!("C{HIS}")), ("insert", INSERT)]);
            p.features[0].qualifiers = vec![("codon_start".into(), "2".into())];
            p
        };
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert_eq!(f.protein, "MHHHHHHGEAAAKFER", "the leading base is not translated");
        assert!(f.works());

        // And on the downstream part: its codons starting a base in moves what
        // counts as in frame by one.
        let mut q = made(&[("tag", HIS), ("insert", &format!("C{INSERT}"))]);
        q.features[1].qualifiers = vec![("codon_start".into(), "2".into())];
        let g = check(&q, &q.features[0], &q.features[1]).unwrap();
        assert_eq!(g.shift, 1);
        assert_eq!(g.fix(), Some(Fix::Add(2)));
    }

    /// Nothing to answer rather than a wrong answer: two parts on opposite
    /// strands are not a fusion, and neither is a part with no codon in it.
    #[test]
    fn what_is_not_a_fusion_at_all() {
        let mut p = made(&[("tag", HIS), ("insert", INSERT)]);
        p.features[1].strand = Strand::Reverse;
        assert!(check(&p, &p.features[0], &p.features[1]).is_none());
        assert!(candidates(&p).is_empty());

        let mut q = made(&[("tag", HIS), ("bit", "GG")]);
        q.features[1].end = q.features[1].start + 2;
        assert!(check(&q, &q.features[0], &q.features[1]).is_none());
    }

    /// The rule that does the discriminating, checked against real
    /// annotation rather than against my idea of it: **every** CDS on pBR322 —
    /// tet, ROP, bla, one of them on the reverse strand — is annotated with
    /// its terminator. So the file itself says these are three finished
    /// proteins, and nothing is offered as a fusion.
    ///
    /// That is the test that matters most in this module. A tool that cried
    /// "out of frame" about a plasmid's resistance marker would be switched
    /// off within a day, and it would be right to switch it off.
    #[test]
    fn a_real_plasmid_is_three_proteins_and_no_fusions() {
        let path = format!("{}/../samples/pBR322.gb", env!("CARGO_MANIFEST_DIR"));
        let p = Plasmid::parse(&std::fs::read(path).unwrap(), "pBR322.gb").unwrap();
        let cds: Vec<&Feature> = p.features.iter().filter(|f| f.kind == "CDS").collect();
        assert_eq!(cds.len(), 3);
        for f in &cds {
            assert!(ends_in_stop(&p, f), "{} does not end in a stop codon", f.label);
        }
        assert!(candidates(&p).is_empty());
        assert!(fusions(&p).is_empty());
    }

    /// A file with no CDS features at all — NCBI's pUC19 record is one — has
    /// nothing to say, and says nothing. Not an error, not an empty verdict.
    #[test]
    fn a_file_with_no_parts_says_nothing() {
        let path = format!("{}/../samples/pUC19.gb", env!("CARGO_MANIFEST_DIR"));
        let p = Plasmid::parse(&std::fs::read(path).unwrap(), "pUC19.gb").unwrap();
        assert!(p.features.iter().all(|f| f.kind != "CDS"));
        assert!(fusions(&p).is_empty());
    }

    /// What the junction looks like, which is the only part of a 400-residue
    /// fusion anybody reads.
    #[test]
    fn the_junction_is_what_a_person_checks() {
        let p = made(&[("6xHis", HIS), ("insert", INSERT)]);
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert_eq!(f.junction(4), "\u{2026}HHHH|GEAA\u{2026}");
        assert_eq!(f.junction(40), "MHHHHHH|GEAAAKFER", "nothing to cut, so no ellipses");

        let q = made(&[("6xHis", HIS), ("", "G"), ("insert", INSERT)]);
        let g = check(&q, &q.features[0], &q.features[1]).unwrap();
        assert_eq!(g.junction(40), "MHHHHHH|G", "the wrong frame, one residue and a stop");
    }

    /// Out of frame and no stop codon to show for it. A stretch can be
    /// stop-free in more than one frame — `GCA` repeated reads `AGC` shifted —
    /// and then the molecule makes a protein rather than nothing: the wrong
    /// one, with none of the downstream part's own codons in it.
    ///
    /// The fixture for the browser check landed here by accident, carving its
    /// parts out of a stop-free reading frame, and caught the sentence
    /// claiming the protein "stops" at a stop codon that does not exist.
    #[test]
    fn a_wrong_frame_can_be_stop_free_and_the_sentence_must_not_invent_a_stop() {
        let p = made(&[("tag", HIS), ("", "G"), ("insert", &"GCA".repeat(9))]);
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert_eq!(f.shift, 1);
        assert_eq!(f.stop, None, "nothing in this frame stops");
        assert!(!f.works());
        assert_eq!(f.fix(), Some(Fix::Add(2)));
        let line = f.line();
        assert!(line.contains("reads straight through insert in the wrong frame"), "{line}");
        assert!(line.contains("none of insert's own codons are made"), "{line}");
        assert!(!line.contains("stops"), "{line}");
    }

    /// The answer a browser found. Asked about pBR322's `tet` and `ROP`, the
    /// module said ROP was two bases out of frame and offered to add one at
    /// the junction — arithmetic that is correct and advice that is absurd:
    /// `tet` ends in its own stop codon six hundred bases earlier, and
    /// nothing done to a junction will make a protein read through a
    /// terminator.
    ///
    /// So a stop inside the upstream part is the answer, ahead of the frame.
    /// It is also the one stop codon that cannot be an artefact of the frame
    /// being read, since it is in that frame by definition.
    #[test]
    fn a_part_that_terminates_itself_says_so_before_anything_about_frame() {
        // Two real genes, far apart, the first with its own terminator and
        // the second out of frame with it: all three things at once.
        let p = made(&[("tet", "ATGGGTGAAGCTTAA"), ("", &"GGCA".repeat(20)), ("rop", INSERT)]);
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert!(f.terminator, "the stop is tet's own last codon");
        assert_eq!(f.stop, Some(12));
        assert_ne!(f.shift, 0, "and it is also out of frame, which is not the answer");
        assert_eq!(f.fix(), Some(Fix::DropStop(12)));

        let line = f.line();
        assert!(line.starts_with("tet ends in its own stop codon, at 13:"), "{line}");
        assert!(line.contains("Remove that stop codon to read into rop"), "{line}");
        assert!(!line.contains("out of frame"), "{line}");
        // And it says they are nowhere near each other, which is the other
        // half of why the old answer was absurd.
        assert!(line.contains("80 bases apart, which is no linker"), "{line}");
    }

    /// The distance remark is a remark, not a verdict: it is added to whatever
    /// the answer was, and only when the two parts are further apart than a
    /// linker could be.
    #[test]
    fn far_apart_is_said_once_at_the_end() {
        let near = made(&[("tag", HIS), ("", "GGC"), ("insert", INSERT)]);
        let f = check(&near, &near.features[0], &near.features[1]).unwrap();
        assert!(f.works());
        assert!(!f.line().contains("no linker"), "{}", f.line());

        let far = made(&[("tag", HIS), ("", &"GGCGCA".repeat(20)), ("insert", INSERT)]);
        let g = check(&far, &far.features[0], &far.features[1]).unwrap();
        assert_eq!(g.gap, 120);
        assert!(g.works(), "120 bases is a whole number of codons, so it does read through");
        let line = g.line();
        assert!(line.contains("read as one protein"), "{line}");
        assert!(line.ends_with("120 bases apart, which is no linker \u{2014} check these are the two parts you meant."), "{line}");
    }
}

/// The sentences, verbatim.
///
/// The numbers in this module were all checked by printing them and reading
/// them, which is the only way the wrong-frame sentence was caught saying
/// "stops after 8 residues" about a protein whose first seven residues are
/// exactly what somebody ordered. A count that is right and reads as a
/// different claim is a bug in the only part of this module anybody sees.
#[cfg(test)]
mod reads_as_english {
    use super::tests::{HIS, INSERT, made};
    use super::*;

    fn line(parts: &[(&str, &str)]) -> String {
        let p = made(parts);
        check(&p, &p.features[0], &p.features[1]).unwrap().line()
    }

    #[test]
    fn every_verdict_in_words() {
        assert_eq!(
            line(&[("6xHis", HIS), ("insert", INSERT)]),
            "6xHis and insert read as one protein of 16 residues (7 then 9); they join directly."
        );
        assert_eq!(
            line(&[("6xHis", HIS), ("", "GGCGGCAGC"), ("insert", INSERT)]),
            "6xHis and insert read as one protein of 19 residues (10 then 9); 9 bases between \
             them, 3 codons."
        );
        assert_eq!(
            line(&[("6xHis", HIS), ("", "G"), ("insert", INSERT)]),
            "insert is 1 base out of frame with 6xHis: the protein runs into the wrong frame and \
             stops 1 residue past the end of 6xHis. Add 2 bases at the junction, or remove 1."
        );
        assert_eq!(
            line(&[("6xHis", HIS), ("", "GG"), ("insert", INSERT)]),
            // Two bases out and nothing stops it: the shifted frame over
            // these bases happens to be stop-free, so the molecule makes a
            // protein — the wrong one. The first draft of this sentence said
            // it stopped, at a stop codon nobody could have found.
            "insert is 2 bases out of frame with 6xHis: the protein reads straight through insert \
             in the wrong frame, so none of insert's own codons are made. Add 1 base at the \
             junction, or remove 2."
        );
        assert_eq!(
            line(&[("insert", INSERT), ("", "TAA"), ("6xHis", "CATCATCATCATCATCAT")]),
            "insert is in frame with 6xHis, but a stop codon at 28 ends the protein first, so \
             none of 6xHis is translated. Remove that stop codon to make the fusion."
        );
        assert_eq!(
            line(&[("insert", INSERT), ("tag", "CATCATTAACATCAT")]),
            "insert reads into tag in frame, then a stop codon at 34 cuts it short: 2 of 5 \
             residues of tag. Remove that stop codon."
        );
    }

    /// A part with no label is named by its kind rather than by nothing at
    /// all, since "and  read as one protein" is not a sentence.
    #[test]
    fn an_unlabelled_part_still_has_a_name() {
        let mut p = made(&[("6xHis", HIS), ("insert", INSERT)]);
        p.features[1].label = "  ".into();
        let f = check(&p, &p.features[0], &p.features[1]).unwrap();
        assert!(f.line().starts_with("6xHis and CDS read as one protein"), "{}", f.line());
    }
}
