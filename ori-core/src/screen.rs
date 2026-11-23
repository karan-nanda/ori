//! Which digest tells these constructs apart?
//!
//! Four plates of colonies, two constructs that differ by a swapped promoter,
//! and the question is not "where does EcoRI cut" — it is **which enzyme do I
//! put in the tube so that one gel answers the question**. Every editor can
//! show the digest of one plasmid. The decision in front of somebody is a
//! comparison across several, and it is taken at the bench with a catalogue
//! and a guess.
//!
//! The naive answer is to digest both with everything and keep the enzymes
//! whose fragment lists differ. It is wrong in the way that matters: **a gel
//! is not a list of numbers.** 4.0 kb and 4.3 kb are different numbers and
//! the same band, 180 bp is a number and not a band at all, and an enzyme
//! that gives eleven fragments to nine gives a smear either way. An answer
//! made of differences nobody can see is worse than no answer, because it is
//! acted on and the gel comes back ambiguous.
//!
//! So this judges the **gel**, through the same [`digest::migration`] curve
//! the gel on screen is drawn with: a band exists if it is inside the range
//! an agarose gel resolves, and two bands are different bands only if they
//! run far enough apart to be read as two. See [`RESOLVES`].
//!
//! What it refuses to do:
//!
//! - **Suggest a double digest.** 249 distinct enzyme behaviours make some
//!   31,000 pairs, each needing a digest of every construct, and a single
//!   enzyme nearly always exists. If none does, that is said rather than
//!   worked around.
//! - **Rank an enzyme that separates only some of them above one that
//!   separates all.** With three constructs, "tells A from B" is not an
//!   answer to "tell these apart", and offering it first invites somebody to
//!   run it and believe the result. Partial answers are kept, last, and
//!   labelled with the pairs they leave together.
//! - **Call two gels different because one has a band at 240 bp.** Those are
//!   counted and reported as hidden, never as the difference.
//! - **Pretend it can tell identical molecules apart.** Two constructs that
//!   are the same sequence, or the same sequence written from another start
//!   point, have the same gel under every enzyme. That is reported as what it
//!   is — [`Screen::same`] — because "no enzyme distinguishes them" invites a
//!   hunt, and the answer is that there is nothing to distinguish.

use crate::digest::{self, migration, migration_supercoiled};
use crate::enzymes::{self, Enzyme};
use crate::pcr;
use crate::primer::TmConditions;
use crate::plasmid::Plasmid;

/// How far apart two bands must run to be read as two, as a fraction of the
/// gel.
///
/// Expressed on the gel rather than in bases on purpose, because that is
/// where the eye is. Over the useful range the migration curve is linear in
/// log10(size), so one number covers the whole gel honestly: 4% of the run
/// is a factor of 1.19 in size, so at 1 kb two bands must differ by about
/// 200 bp to be separate bands, and at 5 kb by about a kilobase. Both match
/// what a 1% gel actually shows — and the second is the number the naive
/// list-of-sizes answer gets wrong every time.
pub const RESOLVES: f64 = 0.04;

/// The smallest fragment that is a band. Below this it is faint, diffuse and
/// at the very bottom of the gel next to the primers and the dye.
pub const SMALLEST: usize = 250;

/// And the largest. Above it everything piles up at the top of the gel, where
/// 15 kb and 25 kb are one band.
pub const LARGEST: usize = 20_000;

/// A band on a gel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Band {
    pub bp: usize,
    /// Where it runs, 0 at the well and 1 at the bottom.
    pub at: f64,
    /// An uncut circular plasmid, which runs ahead of its length. Flagged
    /// because its position is the roughest thing on the gel and should
    /// never be the whole of a difference.
    pub supercoiled: bool,
    /// How many fragments run at this band. More than one is a doublet: two
    /// fragments of nearly the same size are one brighter band, not two.
    ///
    /// Counted rather than discarded, because discarding it was a bug worth
    /// remembering — the dropped fragment was reported under `hidden`, so a
    /// lane claimed a fragment "too small to see" that was 1,240 bases long
    /// and the sizes did not add up to the plasmid.
    pub fragments: usize,
}

/// One lane: what this enzyme does to one construct.
#[derive(Debug, Clone, PartialEq)]
pub struct Lane {
    /// Largest first, which is how a gel is read top-down — and a trap
    /// worth naming, since `bands[0]` is therefore the *biggest* band and
    /// a test that reaches for the small one by index gets the other.
    pub bands: Vec<Band>,
    /// Fragments too small or too large to be a band, which are reported
    /// but never counted as a difference.
    pub hidden: usize,
    /// The enzyme does not cut this construct at all.
    pub uncut: bool,
}

impl Lane {
    /// How a lane of a circular plasmid under one enzyme looks.
    pub fn of(p: &Plasmid, e: &'static Enzyme) -> Lane {
        let d = digest::digest(p, &[e]);
        if d.uncut_circular {
            // Not a fragment: the whole plasmid, supercoiled, running at a
            // position that depends on the buffer and the stain.
            return Lane {
                bands: vec![Band {
                    bp: p.len(),
                    at: migration_supercoiled(p.len()),
                    supercoiled: true,
                    fragments: 1,
                }],
                hidden: 0,
                uncut: true,
            };
        }
        let mut bands: Vec<Band> = Vec::new();
        let mut hidden = 0;
        for f in &d.fragments {
            if (SMALLEST..=LARGEST).contains(&f.len) {
                bands.push(Band {
                    bp: f.len,
                    at: migration(f.len),
                    supercoiled: false,
                    fragments: 1,
                });
            } else {
                hidden += 1;
            }
        }
        // Two fragments of nearly the same size are one band on the gel, not
        // two: a doublet is read as a single brighter band, and counting it
        // twice is how a "difference in band count" becomes a difference
        // nobody can see.
        bands.sort_by(|a, b| a.at.partial_cmp(&b.at).unwrap());
        let mut merged: Vec<Band> = Vec::new();
        for b in bands {
            match merged.last_mut() {
                Some(m) if (b.at - m.at).abs() < RESOLVES => m.fragments += 1,
                _ => merged.push(b),
            }
        }
        Lane { bands: merged, hidden, uncut: false }
    }
}

/// What makes two lanes tell their constructs apart, in the order they are
/// worth trusting — which is **not** the order they look convincing in.
///
/// Cut against not cut is the most obvious thing on a gel and the least
/// safe answer, because a lane with no bands in it is also what a dead
/// enzyme, a wrong buffer or a forgotten tube looks like. A difference
/// between two lanes that both plainly digested carries its own proof that
/// the digest worked; an empty lane carries none. So it is ranked last,
/// offered when nothing better exists, and the sentence says so.
#[derive(Debug, Clone, PartialEq)]
pub enum Why {
    /// One is cut and the other is not.
    OneIsUncut,
    /// Different numbers of bands — more robust than a shifted band, since
    /// it survives a gel that ran badly.
    BandCount(usize, usize),
    /// A band in one lane with nothing near it in the other, named by size.
    BandAt(usize),
}

/// One enzyme's answer.
#[derive(Debug, Clone, PartialEq)]
pub struct Choice {
    pub enzyme: &'static Enzyme,
    /// One lane per construct, in the order they were given.
    pub lanes: Vec<Lane>,
    /// The pairs this enzyme leaves looking the same, as indices into the
    /// constructs. Empty means it separates all of them.
    pub together: Vec<(usize, usize)>,
    /// Why each separated pair is separated, worst-looking first.
    pub why: Vec<Why>,
    /// How obvious the answer is: the largest gap between a band in one lane
    /// and the nearest band in another, as a fraction of the gel.
    pub clearest: f64,
}

impl Choice {
    /// Does it answer the question that was asked?
    pub fn separates_all(&self) -> bool {
        self.together.is_empty()
    }

    /// The most bands in any lane. A gel with four bands is read; one with
    /// fourteen is a smear, whatever the arithmetic says.
    pub fn most_bands(&self) -> usize {
        self.lanes.iter().map(|l| l.bands.len()).max().unwrap_or(0)
    }

    /// How crowded the worst lane is — **counting the fragments too small to
    /// see**, which is the part that was wrong at first.
    ///
    /// An 18-cut digest of pBR322 shows three bands and fifteen fragments
    /// piled at the bottom of the gel. Judged on its visible bands alone it
    /// looks like the cleanest answer available, and on the bench it is a
    /// smear with three bands over it.
    pub fn crowding(&self) -> usize {
        self.lanes.iter().map(|l| l.bands.len() + l.hidden).max().unwrap_or(0)
    }

    /// One sentence: what to expect in each lane.
    pub fn expect(&self, names: &[String]) -> Vec<String> {
        self.lanes
            .iter()
            .enumerate()
            .map(|(i, l)| {
                let name = names.get(i).cloned().unwrap_or_else(|| format!("construct {}", i + 1));
                if l.uncut {
                    return format!("{name}: not cut — runs as supercoiled plasmid.");
                }
                let sizes: Vec<String> = l
                    .bands
                    .iter()
                    .map(|b| match b.fragments {
                        1 => size(b.bp),
                        2 => format!("{} (a doublet)", size(b.bp)),
                        n => format!("{} ({n} fragments in one band)", size(b.bp)),
                    })
                    .collect();
                let mut s = format!("{name}: {}", join(&sizes));
                if l.hidden > 0 {
                    s.push_str(&format!(
                        ", plus {} fragment{} too small or too large to see",
                        l.hidden,
                        if l.hidden == 1 { "" } else { "s" }
                    ));
                }
                s.push('.');
                s
            })
            .collect()
    }
}

/// The answer to "which digest tells these apart".
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Screen {
    /// Enzymes that separate every construct from every other, best first.
    pub choices: Vec<Choice>,
    /// Enzymes that separate some pairs but not all, best first. Only worth
    /// reading when `choices` is empty.
    pub partial: Vec<Choice>,
    /// Pairs of constructs with the same sequence, which no gel can
    /// distinguish — not a failure to report as one.
    pub same: Vec<(usize, usize)>,
    /// How many constructs were compared.
    ///
    /// Carried so that "nothing distinguishes these" and "nothing was
    /// asked" stay different answers: with every list empty they are
    /// otherwise the same value, and the first deserves a sentence while
    /// the second deserves silence.
    pub examined: usize,
}

impl Screen {
    /// The enzyme to use, if there is one.
    pub fn best(&self) -> Option<&Choice> {
        self.choices.first()
    }

    /// The verdict, and then what it rests on.
    pub fn lines(&self, names: &[String]) -> Vec<String> {
        let name = |i: usize| -> String {
            names.get(i).cloned().unwrap_or_else(|| format!("construct {}", i + 1))
        };
        let mut out = Vec::new();
        if self.examined < 2 {
            return out;
        }
        for &(a, b) in &self.same {
            out.push(format!(
                "{} and {} are the same sequence, so no gel can tell them apart. \
                 Nothing below separates them, and nothing could.",
                name(a),
                name(b)
            ));
        }
        match (self.best(), self.partial.first()) {
            (Some(c), _) => {
                out.push(format!(
                    "Cut with {}: every construct gives a different gel.",
                    c.enzyme.name
                ));
                out.push(match c.why.first() {
                    Some(Why::OneIsUncut) => {
                        "It cuts some of them and not others. That is the most obvious \
                         difference a gel can show and the least safe one, because an \
                         empty lane is also what a failed digest looks like — and \
                         nothing here separates them with both lanes cut, so run a \
                         lane you know cuts beside it."
                            .into()
                    }
                    Some(Why::BandCount(a, b)) => format!(
                        "The band counts differ ({a} against {b}), which survives a gel \
                         that ran badly better than a shifted band does."
                    ),
                    Some(Why::BandAt(bp)) => format!(
                        "The {} band is in one lane and has nothing near it in the \
                         other.",
                        size(*bp)
                    ),
                    None => String::new(),
                });
                out.retain(|s| !s.is_empty());
                out.extend(c.expect(names));
            }
            (None, Some(c)) if self.same.is_empty() => {
                let pairs: Vec<String> = c
                    .together
                    .iter()
                    .map(|&(a, b)| format!("{} and {}", name(a), name(b)))
                    .collect();
                out.push(format!(
                    "No single enzyme separates all of them. {} comes closest, and \
                     still leaves {} looking the same.",
                    c.enzyme.name,
                    join(&pairs)
                ));
                out.extend(c.expect(names));
            }
            (None, _) if self.same.is_empty() => out.push(
                "No single enzyme gives these constructs different gels. Ori does not \
                 search pairs of enzymes: 249 behaviours are 31,000 combinations, and a \
                 difference this well hidden is better found by sequencing."
                    .into(),
            ),
            _ => {}
        }
        out
    }
}

/// What separates two lanes, and by how much — `None` if a gel would read
/// them as the same.
pub fn compare_lanes(a: &Lane, b: &Lane) -> Option<(Why, f64)> {
    if a.uncut != b.uncut {
        return Some((Why::OneIsUncut, 1.0));
    }
    // Both uncut: the same supercoiled plasmid, give or take a few hundred
    // bases, and supercoiled migration is too rough to call a difference.
    if a.uncut && b.uncut {
        return None;
    }
    // Greedily match each band to the nearest unclaimed band in the other
    // lane. Both lanes are sorted by migration, so nearest-first is enough
    // and no band is matched twice.
    let (mut worst, mut worst_bp) = (0.0f64, 0usize);
    for (left, right) in [(a, b), (b, a)] {
        let mut taken = vec![false; right.bands.len()];
        for band in &left.bands {
            let mut best: Option<(usize, f64)> = None;
            for (j, other) in right.bands.iter().enumerate() {
                if taken[j] {
                    continue;
                }
                let d = (band.at - other.at).abs();
                if best.is_none_or(|(_, bd)| d < bd) {
                    best = Some((j, d));
                }
            }
            match best {
                Some((j, d)) if d < RESOLVES => taken[j] = true,
                // Nothing within reach: this band is the difference, and how
                // far the nearest band is measures how obvious it looks.
                Some((_, d)) => {
                    if d > worst {
                        (worst, worst_bp) = (d.min(1.0), band.bp);
                    }
                }
                None => {
                    if 1.0 > worst {
                        (worst, worst_bp) = (1.0, band.bp);
                    }
                }
            }
        }
    }
    if worst == 0.0 {
        return None;
    }
    // A band count difference is reported as such, because it is the more
    // robust reading: counting bands does not depend on the ladder.
    let why = if a.bands.len() != b.bands.len() {
        Why::BandCount(a.bands.len(), b.bands.len())
    } else {
        Why::BandAt(worst_bp)
    };
    Some((why, worst))
}

/// Which enzyme to put in the tube to tell these constructs apart.
///
/// Walks [`enzymes::prototypes`] — one enzyme per distinct cut behaviour,
/// since offering eight names for the same cut is the same answer eight
/// times.
pub fn tell_apart(constructs: &[Plasmid]) -> Screen {
    let n = constructs.len();
    if n < 2 {
        return Screen::default();
    }
    // Identical sequences first: no enzyme can separate them, and saying so
    // is a different answer from "nothing found".
    let mut same = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            let how = crate::compare::compare(&constructs[i], &constructs[j].seq);
            if how.relation.is_same_molecule() {
                same.push((i, j));
            }
        }
    }

    let mut choices: Vec<Choice> = Vec::new();
    let mut partial: Vec<Choice> = Vec::new();
    for e in enzymes::prototypes() {
        let lanes: Vec<Lane> = constructs.iter().map(|p| Lane::of(p, e)).collect();
        // An enzyme that cuts none of them says nothing, and one that gives
        // a smear cannot be read even where the arithmetic separates them.
        if lanes.iter().all(|l| l.uncut) {
            continue;
        }
        let mut together = Vec::new();
        let mut why: Vec<(Why, f64)> = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                match compare_lanes(&lanes[i], &lanes[j]) {
                    Some(w) => why.push(w),
                    None => together.push((i, j)),
                }
            }
        }
        // Pairs that are the same molecule are not this enzyme's failing.
        together.retain(|p| !same.contains(p));
        if why.is_empty() {
            continue;
        }
        why.sort_by(|x, y| rank(&x.0).cmp(&rank(&y.0)).then(y.1.total_cmp(&x.1)));
        let clearest = why.iter().map(|w| w.1).fold(0.0, f64::max);
        let choice = Choice {
            enzyme: e,
            lanes,
            together: together.clone(),
            why: why.into_iter().map(|w| w.0).collect(),
            clearest,
        };
        if together.is_empty() {
            choices.push(choice);
        } else {
            partial.push(choice);
        }
    }

    for list in [&mut choices, &mut partial] {
        list.sort_by(|a, b| {
            // The order is the whole opinion of the module: a clean gel of
            // few bands, read by the kind of difference that survives a bad
            // run, beats a marginally larger gap on a crowded one.
            rank(a.why.first().unwrap_or(&Why::BandAt(0)))
                .cmp(&rank(b.why.first().unwrap_or(&Why::BandAt(0))))
                .then(a.together.len().cmp(&b.together.len()))
                .then(bucket(a.crowding()).cmp(&bucket(b.crowding())))
                .then(b.clearest.total_cmp(&a.clearest))
                .then(a.enzyme.name.cmp(b.enzyme.name))
        });
    }
    Screen { choices, partial, same, examined: n }
}

/// Which kind of difference to trust most. See [`Why`] for why an uncut
/// lane comes last rather than first.
fn rank(w: &Why) -> u8 {
    match w {
        Why::BandCount(..) => 0,
        Why::BandAt(_) => 1,
        Why::OneIsUncut => 2,
    }
}

/// Band counts in bands: two and four are both easy to read, so the gap
/// between them should not decide the ranking — but two and nine are not.
fn bucket(bands: usize) -> u8 {
    match bands {
        0..=4 => 0,
        5..=7 => 1,
        8..=12 => 2,
        _ => 3,
    }
}

fn size(n: usize) -> String {
    if n >= 1000 {
        format!("{:.1} kb", n as f64 / 1000.0)
    } else {
        format!("{n} bp")
    }
}

fn join(parts: &[String]) -> String {
    match parts {
        [] => "nothing".into(),
        [a] => a.clone(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
    }
}

/// Will this colony PCR tell me which construct I have?
///
/// The commonest screen in the building, and a different question from the
/// one above: not *which enzyme should I choose* — the primers are already
/// decided, usually a stock pair sitting in the freezer — but **what will
/// each candidate give, and will I be able to tell them apart when it does.**
/// An insert-bearing construct at 1.2 kb against an empty vector at 300 bp is
/// a screen worth running. The same two at 1.0 and 1.1 kb is a morning spent
/// proving nothing, and the only honest moment to learn that is before the
/// plate goes in.
///
/// It reuses this module's gel entirely — [`Band`], [`Lane`], [`RESOLVES`],
/// doublets, the invisible fragments — because a PCR product on an agarose
/// gel is read by exactly the same eye as a digest fragment. What it does not
/// reuse is [`Choice`]: there is no enzyme to choose, so the answer is one
/// set of lanes and a verdict about them.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PcrScreen {
    /// One lane per construct, in the order they were given.
    pub lanes: Vec<Lane>,
    /// What each construct gives, kept so the UI can say where a product
    /// comes from and offer its sequence.
    pub products: Vec<Vec<pcr::Product>>,
    /// Pairs this PCR would leave looking the same.
    pub together: Vec<(usize, usize)>,
    /// Pairs that are the same sequence, which no screen can separate.
    pub same: Vec<(usize, usize)>,
    /// The temperature the answer is for, carried for the same reason
    /// [`pcr::Pcr`] carries it: every verdict here is conditional on it.
    pub anneal: f64,
    pub examined: usize,
}

impl PcrScreen {
    /// Does it answer the question?
    pub fn separates_all(&self) -> bool {
        self.together.is_empty()
    }

    /// Constructs this PCR gives nothing at all.
    ///
    /// Worth its own accessor because it is both the most useful result and
    /// the least safe one — see the sentence it produces.
    ///
    /// **Nothing at all**, not merely nothing on the gel: a lane whose only
    /// product is too small to see is [`PcrScreen::unseen`], which is a
    /// different problem with a different fix. Collapsing the two was a real
    /// bug — the M13 pair makes a 103 bp product on pUC19, which is under
    /// [`SMALLEST`], and the lane reported "nothing" while a product was
    /// sitting there. The gel verdict was right (an empty lane and an
    /// invisible band look the same) and the sentence was not, which is
    /// exactly the half a browser gets to see.
    pub fn blank(&self) -> Vec<usize> {
        (0..self.lanes.len())
            .filter(|&i| self.lanes[i].bands.is_empty() && self.lanes[i].hidden == 0)
            .collect()
    }

    /// Constructs whose only products are outside what a gel resolves.
    ///
    /// The lane looks empty and is not: the primers are too close together,
    /// or too far apart, and the fix is to move one rather than to doubt the
    /// reaction.
    pub fn unseen(&self) -> Vec<usize> {
        (0..self.lanes.len())
            .filter(|&i| self.lanes[i].bands.is_empty() && self.lanes[i].hidden > 0)
            .collect()
    }

    /// The verdict, then what it rests on.
    pub fn lines(&self, names: &[String]) -> Vec<String> {
        let name = |i: usize| -> String {
            names.get(i).cloned().unwrap_or_else(|| format!("construct {}", i + 1))
        };
        let mut out = Vec::new();
        if self.examined < 2 {
            return out;
        }
        for &(a, b) in &self.same {
            out.push(format!(
                "{} and {} are the same sequence, so no screen can tell them apart.",
                name(a),
                name(b)
            ));
        }
        if self.separates_all() && self.same.is_empty() {
            out.push(format!(
                "This PCR tells them apart at {:.0} °C: every construct gives a \
                 different band.",
                self.anneal
            ));
        } else if !self.together.is_empty() {
            let pairs: Vec<String> = self
                .together
                .iter()
                .map(|&(a, b)| format!("{} and {}", name(a), name(b)))
                .collect();
            out.push(format!(
                "This PCR will not tell you which you have: {} give bands a gel would \
                 read as the same.",
                join(&pairs)
            ));
        }
        // What to expect in each lane, which is the part somebody writes on
        // the side of the gel before running it.
        for (i, lane) in self.lanes.iter().enumerate() {
            if lane.bands.is_empty() {
                out.push(if lane.hidden == 0 {
                    format!("{}: nothing.", name(i))
                } else {
                    format!(
                        "{}: nothing a gel would show — {} product{} outside {}–{}.",
                        name(i),
                        lane.hidden,
                        if lane.hidden == 1 { "" } else { "s" },
                        size(SMALLEST),
                        size(LARGEST)
                    )
                });
                continue;
            }
            let sizes: Vec<String> = lane
                .bands
                .iter()
                .map(|b| match b.fragments {
                    1 => size(b.bp),
                    n => format!("{} ({n} products in one band)", size(b.bp)),
                })
                .collect();
            let mut s = format!("{}: {}", name(i), join(&sizes));
            if lane.hidden > 0 {
                s.push_str(&format!(
                    ", plus {} product{} too small or too large to see",
                    lane.hidden,
                    if lane.hidden == 1 { "" } else { "s" }
                ));
            }
            s.push('.');
            out.push(s);
        }
        // The caveat, and it is the same one an uncut lane carries in a
        // digest: an empty lane is also what a failed reaction looks like.
        // It matters more here, because "no band means the insert is absent"
        // is how colony screens are actually read and a PCR fails for a
        // dozen ordinary reasons a digest does not.
        let unseen = self.unseen();
        if !unseen.is_empty() {
            let who: Vec<String> = unseen.iter().map(|&i| name(i)).collect();
            out.push(format!(
                "{} would make a product the gel cannot show, which is a lane you \
                 cannot read either way. Move one primer further out.",
                join(&who)
            ));
        }
        let blank = self.blank();
        if !blank.is_empty() {
            let who: Vec<String> = blank.iter().map(|&i| name(i)).collect();
            out.push(format!(
                "Reading {} by an empty lane is reading it by the thing a failed PCR \
                 also looks like. Run a pair you know amplifies on the same colony, \
                 or pick primers that give both a band.",
                join(&who)
            ));
        }
        out
    }
}

/// What a set of primers would give on each of several constructs, and
/// whether a gel could tell the results apart.
///
/// `anneal` is the annealing temperature, as for [`pcr::amplify`] — pass
/// [`pcr::usual_anneal`] for the one a person would set.
pub fn by_pcr(
    constructs: &[Plasmid],
    primers: &[Vec<u8>],
    cond: TmConditions,
    anneal: f64,
) -> PcrScreen {
    let n = constructs.len();
    if n < 2 {
        return PcrScreen { anneal, examined: n, ..Default::default() };
    }
    let mut lanes = Vec::new();
    let mut products = Vec::new();
    for p in constructs {
        let out = pcr::amplify(p, primers, cond, anneal);
        lanes.push(lane_of_products(&out.products));
        products.push(out.products);
    }
    let mut same = Vec::new();
    let mut together = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            let how = crate::compare::compare(&constructs[i], &constructs[j].seq);
            if how.relation.is_same_molecule() {
                same.push((i, j));
                continue;
            }
            if compare_lanes(&lanes[i], &lanes[j]).is_none() {
                together.push((i, j));
            }
        }
    }
    PcrScreen { lanes, products, together, same, anneal, examined: n }
}

/// A lane of PCR products, read by the same rules as a lane of fragments.
///
/// No product is an **empty** lane rather than a band, which is where this
/// differs from an uncut digest: uncut plasmid is a band in the wrong place,
/// and a PCR that makes nothing is nothing.
fn lane_of_products(products: &[pcr::Product]) -> Lane {
    let mut bands: Vec<Band> = Vec::new();
    let mut hidden = 0;
    for p in products {
        let bp = p.len();
        if (SMALLEST..=LARGEST).contains(&bp) {
            bands.push(Band { bp, at: migration(bp), supercoiled: false, fragments: 1 });
        } else {
            hidden += 1;
        }
    }
    bands.sort_by(|a, b| a.at.partial_cmp(&b.at).unwrap());
    let mut merged: Vec<Band> = Vec::new();
    for b in bands {
        match merged.last_mut() {
            Some(m) if (b.at - m.at).abs() < RESOLVES => m.fragments += 1,
            _ => merged.push(b),
        }
    }
    Lane { bands: merged, hidden, uncut: false }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna;

    fn load(name: &str) -> Plasmid {
        let path = format!("{}/../samples/{name}", env!("CARGO_MANIFEST_DIR"));
        Plasmid::parse(&std::fs::read(path).unwrap(), name).unwrap()
    }

    fn enz(n: &str) -> &'static Enzyme {
        Enzyme::by_name(n).unwrap()
    }

    /// The claim the module is for: an enzyme it offers really does give
    /// different gels, read as a gel rather than as a list of numbers.
    #[test]
    fn every_enzyme_offered_gives_lanes_a_gel_could_tell_apart() {
        let a = load("pBR322.gb");
        let b = load("pUC19.gb");
        let out = tell_apart(&[a.clone(), b.clone()]);
        assert!(!out.choices.is_empty(), "nothing offered for two different plasmids");
        for c in &out.choices {
            let (x, y) = (Lane::of(&a, c.enzyme), Lane::of(&b, c.enzyme));
            let (_, gap) = compare_lanes(&x, &y).unwrap_or_else(|| {
                panic!("{} was offered and its lanes read the same", c.enzyme.name)
            });
            assert!(gap >= RESOLVES, "{} separates by {gap}", c.enzyme.name);
            // And every band it rests on is a band somebody can see.
            for lane in [&x, &y] {
                for band in &lane.bands {
                    assert!(
                        lane.uncut || (SMALLEST..=LARGEST).contains(&band.bp),
                        "{} rests on a {} bp band",
                        c.enzyme.name,
                        band.bp
                    );
                }
            }
        }
    }

    /// **The bug the module exists to avoid.** Two constructs differing by
    /// 120 bases in a 4.4 kb fragment have different fragment *lists* and
    /// the same gel. An enzyme whose only difference is that must not be
    /// offered.
    #[test]
    fn a_difference_the_gel_cannot_show_is_not_a_difference() {
        let p = load("pBR322.gb");
        // Take 120 bases out of a stretch no enzyme site sits across.
        let mut shorter = p.clone();
        shorter.delete(1200, 1320).unwrap();
        assert_eq!(shorter.len(), p.len() - 120);

        // A single-cutter: one fragment each, 4,361 against 4,241 bases.
        // Those are different numbers and the same band.
        let one_cut = enz("EcoRI");
        let (x, y) = (Lane::of(&p, one_cut), Lane::of(&shorter, one_cut));
        assert_eq!((x.bands.len(), y.bands.len()), (1, 1));
        assert!(
            compare_lanes(&x, &y).is_none(),
            "4.4 kb against 4.2 kb was called a visible difference"
        );

        // So nothing offered for this pair may rest on that fragment alone.
        let out = tell_apart(&[p.clone(), shorter.clone()]);
        for c in out.choices.iter().chain(&out.partial) {
            assert_ne!(
                c.enzyme.name, "EcoRI",
                "EcoRI was offered: {:?}",
                c.expect(&[])
            );
        }
    }

    /// **An uncut lane is the last answer, not the first.**
    ///
    /// It is the most obvious difference on a gel, and that is exactly why
    /// it was ranked first here at first. It is also what a dead enzyme or
    /// a forgotten tube looks like: a lane with no bands proves nothing on
    /// its own, while two lanes that both plainly digested carry their own
    /// evidence that the reaction worked. pBR322 against pUC19 offers 178
    /// enzymes of both kinds, so the preference is visible in the order.
    #[test]
    fn an_uncut_lane_is_the_last_answer_offered_not_the_first() {
        let out = tell_apart(&[load("pBR322.gb"), load("pUC19.gb")]);
        let best = out.best().expect("nothing offered");
        assert_ne!(best.why.first(), Some(&Why::OneIsUncut), "{:?}", best.expect(&[]));
        assert!(
            best.lanes.iter().all(|l| !l.uncut),
            "the best answer has an empty lane: {:?}",
            best.expect(&[])
        );
        // Both kinds really are available, or the assertion above is vacuous.
        let uncut: Vec<usize> = out
            .choices
            .iter()
            .enumerate()
            .filter(|(_, c)| c.why.first() == Some(&Why::OneIsUncut))
            .map(|(i, _)| i)
            .collect();
        assert!(!uncut.is_empty(), "no cut-against-uncut enzyme to rank below");
        let both_cut = out
            .choices
            .iter()
            .position(|c| c.why.first() != Some(&Why::OneIsUncut))
            .unwrap();
        assert!(
            both_cut < uncut[0],
            "a cut-against-uncut answer ({}) came before a both-cut one",
            out.choices[uncut[0]].enzyme.name
        );
    }

    /// And when an uncut lane is all there is, it is offered — with the
    /// caveat in the sentence rather than in a comment.
    #[test]
    fn an_uncut_lane_is_offered_with_what_it_cannot_prove() {
        let p = load("pUC19.gb");
        let at = p.seq.windows(6).position(|w| w == b"GGATCC").expect("BamHI site");
        let mut without = p.clone();
        // Index 3, not 2: GGATCC already has an A at 2, so setting that one
        // to A changes nothing and the test passed for no reason at first.
        without.seq[at + 3] = b'A';
        assert_ne!(without.seq, p.seq, "the site was not broken");
        let all = tell_apart(&[p, without]);
        let only = all
            .choices
            .iter()
            .find(|c| c.why.first() == Some(&Why::OneIsUncut))
            .expect("no enzyme separates them by cutting one")
            .clone();
        assert!(only.lanes[0].uncut != only.lanes[1].uncut);
        let shown = Screen { choices: vec![only], partial: vec![], same: vec![], examined: 2 };
        let text = shown.lines(&["pUC19".into(), "no BamHI".into()]).join(" ");
        assert!(text.contains("every construct gives a different gel"), "{text}");
        assert!(text.contains("what a failed digest looks like"), "{text}");
        assert!(text.contains("run a lane you know cuts beside it"), "{text}");
        assert!(text.contains("not cut — runs as supercoiled plasmid"), "{text}");
    }

    /// The same molecule written from a different start point has the same
    /// gel under every enzyme, and that is an answer rather than a failure.
    #[test]
    fn the_same_molecule_rotated_is_reported_as_the_same() {
        let p = load("pBR322.gb");
        let mut rotated = p.clone();
        rotated.seq.rotate_left(1700);
        rotated.features.clear();
        let out = tell_apart(&[p.clone(), rotated]);
        assert_eq!(out.same, vec![(0, 1)]);
        assert!(out.choices.is_empty(), "an enzyme was offered for one molecule");
        let text = out.lines(&["mine".into(), "theirs".into()]).join(" ");
        assert!(text.contains("are the same sequence"), "{text}");
        assert!(text.contains("nothing could"), "{text}");
    }

    /// Three constructs, where the honest answer may be "no single enzyme".
    /// Whatever it is, a partial answer must never outrank a complete one,
    /// and the pairs left together have to be named.
    #[test]
    fn a_partial_answer_never_outranks_a_complete_one() {
        let a = load("pBR322.gb");
        let b = load("pUC19.gb");
        let mut c = a.clone();
        // A 300-base deletion: enough to move a band, not enough for every
        // enzyme to notice.
        c.delete(600, 900).unwrap();
        let out = tell_apart(&[a, b, c]);
        for p in &out.partial {
            assert!(
                !p.together.is_empty(),
                "{} is in partial with nothing left together",
                p.enzyme.name
            );
        }
        for ch in &out.choices {
            assert!(ch.separates_all(), "{} is in choices with pairs together", ch.enzyme.name);
        }
        let names = ["pBR322".to_string(), "pUC19".to_string(), "pBR322 Δ300".to_string()];
        let text = out.lines(&names).join(" ");
        if out.choices.is_empty() {
            assert!(text.contains("No single enzyme separates all of them"), "{text}");
            assert!(text.contains("looking the same"), "{text}");
        } else {
            assert!(text.contains("every construct gives a different gel"), "{text}");
            // Three lanes, all named.
            for n in &names {
                assert!(text.contains(n.as_str()), "{n} missing from {text}");
            }
        }
    }

    /// A doublet is one band. Two fragments of nearly the same size must not
    /// be counted as two, or "the band counts differ" becomes a difference
    /// nobody can see — the same mistake as the one above, one level in.
    #[test]
    fn two_fragments_of_the_same_size_are_one_band() {
        let p = load("pBR322.gb");
        let e = enzymes::prototypes()
            .find(|e| {
                let d = digest::digest(&p, &[e]);
                d.fragments.len() >= 2
                    && d.fragments.windows(2).any(|w| {
                        let (x, y) = (w[0].len, w[1].len);
                        x >= SMALLEST
                            && y >= SMALLEST
                            && (migration(x) - migration(y)).abs() < RESOLVES
                    })
            })
            .expect("no enzyme gives pBR322 a doublet");
        let d = digest::digest(&p, &[e]);
        let lane = Lane::of(&p, e);
        let visible = d.fragments.iter().filter(|f| (SMALLEST..=LARGEST).contains(&f.len)).count();
        assert!(
            lane.bands.len() < visible,
            "{} gives {visible} visible fragments and {} bands: the doublet was counted twice",
            e.name,
            lane.bands.len()
        );
    }

    /// Fragments too small to see are counted and said, not silently
    /// dropped: "plus 3 fragments too small to see" is the difference
    /// between a gel that matches the prediction and one that does not.
    #[test]
    fn invisible_fragments_are_admitted() {
        let p = load("pBR322.gb");
        let e = enzymes::prototypes()
            .find(|e| digest::digest(&p, &[e]).fragments.iter().any(|f| f.len < SMALLEST))
            .expect("no enzyme gives pBR322 a tiny fragment");
        let lane = Lane::of(&p, e);
        assert!(lane.hidden > 0);
        let c = Choice {
            enzyme: e,
            lanes: vec![lane],
            together: vec![],
            why: vec![],
            clearest: 0.0,
        };
        let said = c.expect(&["pBR322".into()]).join(" ");
        assert!(said.contains("too small or too large to see"), "{said}");
    }

    /// One construct is not a comparison, and nothing is invented for it.
    #[test]
    fn one_construct_is_not_a_question() {
        let p = load("pBR322.gb");
        let out = tell_apart(std::slice::from_ref(&p));
        assert_eq!(out, Screen::default());
        assert!(out.lines(&[]).is_empty());
        assert!(tell_apart(&[]).lines(&[]).is_empty());
    }

    /// The resolution rule, stated as numbers so that changing [`RESOLVES`]
    /// has to be a decision rather than an accident.
    #[test]
    fn what_the_gel_can_and_cannot_separate() {
        let band = |bp: usize| Lane {
            bands: vec![Band { bp, at: migration(bp), supercoiled: false, fragments: 1 }],
            hidden: 0,
            uncut: false,
        };
        // At 1 kb, 200 bp apart is two bands and 100 bp apart is one.
        assert!(compare_lanes(&band(1000), &band(1250)).is_some());
        assert!(compare_lanes(&band(1000), &band(1100)).is_none());
        // At 5 kb it takes a kilobase.
        assert!(compare_lanes(&band(5000), &band(6500)).is_some());
        assert!(compare_lanes(&band(5000), &band(5400)).is_none());
        // And past the ends of the gel, nothing is separated at all.
        assert!(compare_lanes(&band(22_000), &band(30_000)).is_none());
        let tiny = Lane { bands: vec![], hidden: 2, uncut: false };
        assert!(compare_lanes(&tiny, &tiny).is_none());
    }

    /// Reverse-complementing a construct must not change the answer: a
    /// digest is a property of the molecule, not of which strand somebody
    /// wrote down.
    #[test]
    fn the_answer_does_not_depend_on_which_strand_was_written() {
        let a = load("pBR322.gb");
        let b = load("pUC19.gb");
        let mut flipped = b.clone();
        flipped.seq = dna::revcomp(&b.seq);
        flipped.features.clear();
        let one = tell_apart(&[a.clone(), b]);
        let two = tell_apart(&[a, flipped]);
        assert_eq!(
            one.best().map(|c| c.enzyme.name),
            two.best().map(|c| c.enzyme.name),
            "the strand it was written on changed the enzyme"
        );
    }
}

#[cfg(test)]
mod reads_as_english {
    //! The answer as somebody reads it, asserted whole.
    //!
    //! Reading it is what found two of the bugs in this module: a merged
    //! doublet reported as a fragment "too small to see" (so the sizes did
    //! not add up to the plasmid), and a cut-against-uncut enzyme offered as
    //! the clearest answer when it is the least safe one.

    use super::*;

    fn load(name: &str) -> Plasmid {
        let path = format!("{}/../samples/{name}", env!("CARGO_MANIFEST_DIR"));
        Plasmid::parse(&std::fs::read(path).unwrap(), name).unwrap()
    }

    fn names(xs: &[&str]) -> Vec<String> {
        xs.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn two_different_plasmids() {
        let out = tell_apart(&[load("pBR322.gb"), load("pUC19.gb")]);
        assert_eq!(
            out.lines(&names(&["pBR322", "pUC19"])),
            [
                "Cut with AccI: every construct gives a different gel.",
                "The band counts differ (2 against 1), which survives a gel that ran \
                 badly better than a shifted band does.",
                "pBR322: 2.8 kb and 1.6 kb.",
                "pUC19: 2.7 kb.",
            ]
        );
    }

    /// A doublet is named as one. The arithmetic is the point: 1.5 + 1.3 +
    /// 1.3 + 0.321 is pBR322 to within the one fragment it admits it cannot
    /// show, and before the fix the second 1.3 kb was counted as that
    /// invisible fragment instead.
    #[test]
    fn a_doublet_is_one_band_and_says_so() {
        let p = load("pBR322.gb");
        let e = Enzyme::by_name("BmrI").unwrap();
        let lane = Lane::of(&p, e);
        let c = Choice {
            enzyme: e,
            lanes: vec![lane.clone()],
            together: vec![],
            why: vec![],
            clearest: 0.0,
        };
        assert_eq!(
            c.expect(&names(&["pBR322"])),
            ["pBR322: 1.5 kb, 1.3 kb (a doublet) and 321 bp, plus 1 fragment too small \
              or too large to see."]
        );
        // Counting the doublet twice at its representative size is
        // approximate by design — the two fragments in it differ by up to
        // RESOLVES — so the sum is allowed that slack plus the one fragment
        // the lane admits it cannot show. What it is not allowed is to be
        // out by a whole band, which is what the bug did: 1,240 bases
        // vanished into "too small to see".
        let accounted: usize = lane.bands.iter().map(|b| b.bp * b.fragments).sum();
        assert!(
            accounted.abs_diff(p.len()) < 2 * SMALLEST,
            "the bands account for {accounted} of {} bases",
            p.len()
        );
    }
}

#[cfg(test)]
mod by_pcr_tests {
    //! The colony screen: one pair of primers, several candidates.

    use super::*;
    use crate::dna;

    fn load(name: &str) -> Plasmid {
        let path = format!("{}/../samples/{name}", env!("CARGO_MANIFEST_DIR"));
        Plasmid::parse(&std::fs::read(path).unwrap(), name).unwrap()
    }

    fn names(xs: &[&str]) -> Vec<String> {
        xs.iter().map(|s| s.to_string()).collect()
    }

    /// An insert and an empty vector, screened with primers that sit either
    /// side of the insertion point — which is how a colony screen is really
    /// designed. The two bands must come out as the two sizes somebody would
    /// write on the gel, and the verdict must be that the screen works.
    #[test]
    fn an_insert_against_an_empty_vector() {
        let empty = load("pUC19.gb");
        // 900 bases dropped in at 420, between the two priming sites.
        let mut filled = empty.clone();
        let insert: Vec<u8> = (0..900)
            .map(|i: usize| b"ACGT"[(i * 7 + i / 5 + i % 3) % 4])
            .collect();
        filled.replace(420, 420, &insert).unwrap();
        assert_eq!(filled.len(), empty.len() + 900);

        let fwd = empty.subseq(300, 322);
        let rev = dna::revcomp(&empty.subseq(600, 622));
        let primers = [fwd, rev];
        let cond = TmConditions::default();
        let at = pcr::usual_anneal(&primers, cond);
        let out = by_pcr(&[empty, filled], &primers, cond, at);

        assert!(out.separates_all(), "{:?}", out.lines(&[]));
        assert_eq!(out.lanes[0].bands.len(), 1);
        assert_eq!(out.lanes[1].bands.len(), 1);
        assert_eq!(out.lanes[0].bands[0].bp, 322);
        assert_eq!(out.lanes[1].bands[0].bp, 322 + 900);
        assert!(out.blank().is_empty());
        let text = out.lines(&names(&["empty", "with insert"])).join(" ");
        assert!(text.contains("tells them apart"), "{text}");
        assert!(text.contains("empty: 322 bp."), "{text}");
        assert!(text.contains("with insert: 1.2 kb."), "{text}");
        // No empty lane, so no caveat about one.
        assert!(!text.contains("failed PCR"), "{text}");
    }

    /// **The answer worth paying for**: a screen that cannot work, said
    /// before the plate goes in. A 120-base insert between the same primers
    /// moves the band from 322 to 442 bp — different numbers, and on a gel
    /// the same band at that size.
    #[test]
    fn a_screen_that_cannot_work_is_said_so_before_it_is_run() {
        let empty = load("pUC19.gb");
        let mut filled = empty.clone();
        let insert: Vec<u8> = (0..60).map(|i: usize| b"ACGT"[(i * 3 + i % 5) % 4]).collect();
        filled.replace(420, 420, &insert).unwrap();

        let primers = [empty.subseq(300, 322), dna::revcomp(&empty.subseq(600, 622))];
        let cond = TmConditions::default();
        let at = pcr::usual_anneal(&primers, cond);
        let out = by_pcr(&[empty, filled], &primers, cond, at);

        assert_eq!(out.lanes[0].bands[0].bp, 322);
        assert_eq!(out.lanes[1].bands[0].bp, 382);
        assert_eq!(out.together, vec![(0, 1)], "{:?}", out.lines(&[]));
        let text = out.lines(&names(&["empty", "short insert"])).join(" ");
        assert!(text.contains("will not tell you which you have"), "{text}");
        assert!(text.contains("empty and short insert"), "{text}");
        // And it still says what each lane gives, because the next question
        // is "what would work", and that starts from these numbers.
        assert!(text.contains("empty: 322 bp."), "{text}");
        assert!(text.contains("short insert: 382 bp."), "{text}");
    }

    /// Insert-specific primers: one construct amplifies and the other gives
    /// nothing. That separates them, and the caveat has to be said — reading
    /// a colony by an empty lane is reading it by the thing a failed PCR
    /// looks like, which is how colony screens actually go wrong.
    #[test]
    fn an_empty_lane_separates_them_and_is_told_what_it_cannot_prove() {
        let empty = load("pUC19.gb");
        let mut filled = empty.clone();
        // Deterministic but not periodic. The arithmetic filler used at
        // first repeats every eighty-odd bases, which planted a second
        // priming site and gave the lane a second product — a reminder that
        // a made-up sequence is a sequence, and this module reads sequences.
        let mut x: u64 = 0xA17E;
        let insert: Vec<u8> = (0..900)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect();
        filled.replace(420, 420, &insert).unwrap();

        // Both primers inside the insert, so the empty vector has no site.
        let primers = [
            filled.subseq(500, 522),
            dna::revcomp(&filled.subseq(1000, 1022)),
        ];
        let want = 1022 - 500;
        let cond = TmConditions::default();
        let at = pcr::usual_anneal(&primers, cond);
        let out = by_pcr(&[empty, filled], &primers, cond, at);

        assert_eq!(out.blank(), vec![0]);
        assert!(out.separates_all(), "{:?}", out.lines(&[]));
        assert_eq!(out.lanes[1].bands.len(), 1, "{:?}", out.lines(&[]));
        assert_eq!(out.lanes[1].bands[0].bp, want);
        let text = out.lines(&names(&["empty", "with insert"])).join(" ");
        assert!(text.contains("empty: nothing."), "{text}");
        assert!(text.contains(&format!("with insert: {want} bp")), "{text}");
        assert!(text.contains("the thing a failed PCR also looks like"), "{text}");
        assert!(text.contains("pair you know amplifies"), "{text}");
    }

    /// The bug a browser found. The M13 pair makes 103 bases on pUC19 —
    /// a real product, under [`SMALLEST`], and so not a band. The lane said
    /// "nothing", which is the one thing it is not: there is a product, and
    /// the fix is to move a primer rather than to suspect the reaction.
    ///
    /// The verdict is unchanged and correct — an invisible band and an empty
    /// lane look identical on a gel, so this pair cannot tell pUC19 from
    /// pBR322. It is the sentence under it that was wrong.
    #[test]
    fn a_product_too_small_to_see_is_not_nothing() {
        let u = load("pUC19.gb");
        let p = load("pBR322.gb");
        let primers = [b"GTAAAACGACGGCCAGT".to_vec(), b"CAGGAAACAGCTATGAC".to_vec()];
        let cond = TmConditions::default();
        let at = pcr::usual_anneal(&primers, cond);
        let out = by_pcr(&[u, p], &primers, cond, at);

        // There is a product, and it is not a band.
        assert_eq!(out.products[0].len(), 1);
        assert_eq!(out.products[0][0].len(), 103);
        assert!(out.lanes[0].bands.is_empty());
        assert_eq!(out.lanes[0].hidden, 1);
        assert_eq!(out.unseen(), vec![0]);
        assert_eq!(out.blank(), vec![1]);
        // And the gel really cannot be read, which is the honest verdict.
        assert_eq!(out.together, vec![(0, 1)]);

        let text = out.lines(&names(&["pUC19", "pBR322"])).join(" ");
        assert!(text.contains("pUC19: nothing a gel would show"), "{text}");
        assert!(text.contains("250 bp–20.0 kb"), "{text}");
        assert!(text.contains("Move one primer further out"), "{text}");
        // pBR322 really has nothing, and keeps the other caveat.
        assert!(text.contains("pBR322: nothing."), "{text}");
        assert!(text.contains("the thing a failed PCR also looks like"), "{text}");
    }

    /// Two products in one lane are two bands, and the gel's own rules apply
    /// to them: a construct that gives 1.2 kb and 1.25 kb shows one band, so
    /// a screen resting on that difference does not work.
    #[test]
    fn the_gels_own_rules_apply_to_products_too() {
        let p = load("pBR322.gb");
        // One primer planted twice, 1,200 and 1,250 bases from the reverse
        // site: two products a gel reads as one band.
        let motif = p.subseq(1000, 1022);
        let mut seq = p.seq.clone();
        seq[1050..1072].copy_from_slice(&motif);
        let twin = Plasmid { seq, ..p.clone() };
        let primers = [motif, dna::revcomp(&twin.subseq(2250, 2272))];
        let cond = TmConditions::default();
        let at = pcr::usual_anneal(&primers, cond);
        let out = by_pcr(&[p.clone(), twin.clone()], &primers, cond, at);
        // The doctored construct makes two products; they co-migrate.
        let made = pcr::amplify(&twin, &primers, cond, at);
        assert_eq!(made.products.len(), 2, "{:?}", made.bands());
        assert_eq!(out.lanes[1].bands.len(), 1, "two co-migrating products are two bands");
        assert_eq!(out.lanes[1].bands[0].fragments, 2);
        let text = out.lines(&names(&["pBR322", "doctored"])).join(" ");
        assert!(text.contains("products in one band"), "{text}");
    }

    /// One construct, or none, is not a screen.
    #[test]
    fn fewer_than_two_is_not_a_question() {
        let p = load("pBR322.gb");
        let cond = TmConditions::default();
        let out = by_pcr(std::slice::from_ref(&p), &[p.subseq(0, 22)], cond, 55.0);
        assert!(out.lines(&[]).is_empty());
        assert_eq!(out.examined, 1);
        assert!(by_pcr(&[], &[], cond, 55.0).lines(&[]).is_empty());
    }

    /// Two copies of one construct are the same sequence, and that is said
    /// rather than reported as a screen that failed.
    #[test]
    fn the_same_construct_twice() {
        let p = load("pUC19.gb");
        let primers = [p.subseq(300, 322), dna::revcomp(&p.subseq(600, 622))];
        let cond = TmConditions::default();
        let at = pcr::usual_anneal(&primers, cond);
        let out = by_pcr(&[p.clone(), p.clone()], &primers, cond, at);
        assert_eq!(out.same, vec![(0, 1)]);
        let text = out.lines(&names(&["mine", "the copy"])).join(" ");
        assert!(text.contains("are the same sequence"), "{text}");
        assert!(!text.contains("will not tell you which"), "{text}");
    }
}
