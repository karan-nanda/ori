//! Folding a single strand back on itself: the hairpin search.
//!
//! A primer with a stable hairpin over its 3′ end cannot be extended, and
//! that failure is invisible in its melting temperature. This finds the most
//! stable structure the strand can make with itself, out of the parameters
//! in [`crate::thermo`].
//!
//! # What it searches
//!
//! The standard recursion for nucleic-acid folding, over every pair `(i, j)`
//! that could close a structure:
//!
//! ```text
//! V(i,j) = the best of
//!            closing a hairpin loop between i and j
//!            stacking straight onto V(i+1, j-1)
//!            a bulge or internal loop out to some inner pair V(k,l)
//! ```
//!
//! and then the best `V(i,j)` over the whole strand, with the dangling bases
//! either side of it accounted for.
//!
//! **Multibranch loops are not searched** — structures where one stem opens
//! into two. In a primer of twenty-odd bases there is rarely room for one,
//! and leaving them out can only make Ori read a structure as *less* stable
//! than it is. That is the direction that reads as "this primer is fine", so
//! it is measured rather than assumed harmless: see `tools/oligo_check.py`.
//!
//! The sequence-specific triloop and tetraloop bonuses are missing for the
//! same reason — they are in supplementary material the paper does not
//! carry — and they have the same direction of error. Also measured.
//!
//! # Why it minimises free energy but reports a temperature
//!
//! Stability at 37 °C is what picks the structure; what a user needs to know
//! is whether it is still folded when the primer is trying to anneal, which
//! is a temperature. Both come out of the same (ΔH, ΔS), and a hairpin melts
//! by [`crate::thermo::unimolecular_tm`] — no concentration term, because
//! nothing has to find a partner.

use crate::dna;
use crate::thermo::{self, Loop};

/// Where a fold that merely costs yield is worth speaking up about, °C.
///
/// **Calibrated, not chosen**, and raised from 45 °C to 50 °C on
/// 2026-11-22 once there was something to measure it against that 45 °C
/// had not been measured against: the primers Ori itself designs.
///
/// `tools/oligo_check.py` folds 6,641 oligos sliced out of the sample
/// plasmids, compares every one with Primer3 and sweeps this threshold.
/// The rule it set 45 °C by was the everyday primers — the lowest
/// threshold at which none of the ones people run daily is flagged, since
/// at 40 °C the lacZ reverse primer is and Primer3 finds no hairpin in it
/// at all. But nobody orders a sliced-out oligo. `designdump` prints the
/// 385 primers Ori really hands somebody, out of walks and PCR designs
/// over every sample, and **45 °C put a fold note on 59% of them**. Three
/// notes in five is decoration, and decoration is read past — the same
/// failure as a screen that cries wolf, arrived at from the other end.
///
/// 50 °C brings that to 33%. The price is the miss rate against Primer3,
/// which goes from 12% of its hot hairpins to 30%, and the false-alarm
/// rate falls with it, from 4.9% of oligos to 1.7%.
///
/// That 30% is affordable only because **Ori never tells anybody a primer
/// is clean.** It reports folds it finds and says nothing otherwise, so
/// missing one costs silence rather than a wrong answer. Nothing built on
/// this may turn that silence into "this primer is fine".
///
/// It is affordable *also* only because the kind of fold that does more
/// than cost yield is not held to it — see
/// [`OVER_THREE_PRIME_WARNING_C`].
pub const WORTH_WARNING_C: f64 = 50.0;

/// Where a fold **over the primer's own 3′ end** is worth speaking up
/// about, °C — lower than [`WORTH_WARNING_C`], deliberately.
///
/// These two are not the same question. A fold anywhere else withholds
/// some of the primer and costs yield; a fold over the 3′ end leaves the
/// polymerase nothing to start from, so the primer does not work at all.
/// Raising the threshold on the first kind buys quiet. Raising it on the
/// second buys quiet about the reaction failing.
///
/// So the sweep is read separately for them. Over the 385 primers Ori
/// designs, holding this at 45 °C while the other goes to 50 °C costs
/// **nothing measurable in noise** — the note rate goes 59% → 33%, against
/// 30% if this were raised too — and keeps every one of the 35 folds that
/// sit over a 3′ end. Letting it follow the other threshold up would throw
/// away 11 of those 35, which is a third of the only kind of fold that
/// decides whether a primer works.
pub const OVER_THREE_PRIME_WARNING_C: f64 = 45.0;

/// The largest loop searched. Longer ones are possible but vanishingly
/// unlikely to be the most stable thing a primer does, and bounding this is
/// what keeps the search quick.
const MAX_LOOP: usize = 30;

/// A hairpin: the stem that holds it together and the loop it turns round.
#[derive(Debug, Clone, PartialEq)]
pub struct Hairpin {
    /// Paired positions, outermost first: `(i, j)` means `i` pairs with `j`.
    pub pairs: Vec<(usize, usize)>,
    /// ΔH kcal/mol and ΔS cal/(mol·K) of the whole structure.
    pub dh: f64,
    pub ds: f64,
    /// Free energy at 37 °C, kcal/mol. Negative is stable.
    pub dg37: f64,
    /// Where it melts, °C, by the unimolecular equation.
    pub tm: f64,
}

impl Hairpin {
    /// The outermost pair, which is what holds the whole thing shut.
    pub fn closing(&self) -> Option<(usize, usize)> {
        self.pairs.first().copied()
    }

    /// The innermost pair, against the loop.
    pub fn innermost(&self) -> Option<(usize, usize)> {
        self.pairs.last().copied()
    }

    /// How many bases the loop turns through at the top of the stem.
    ///
    /// Worth saying alongside the stem: two base pairs over a three-base
    /// loop holds together far warmer than two base pairs sounds like it
    /// should, and a reader told only "2 bp stem" will reasonably not
    /// believe the temperature printed beside it.
    pub fn loop_len(&self) -> usize {
        self.innermost().map_or(0, |(i, j)| j - i - 1)
    }

    /// Does this structure hold down the last `reach` bases of the strand —
    /// the 3′ end a polymerase has to start from?
    pub fn covers_three_prime(&self, len: usize, reach: usize) -> bool {
        let from = len.saturating_sub(reach);
        self.pairs.iter().any(|&(i, j)| i >= from || j >= from)
    }
}

fn can_pair(a: u8, b: u8) -> bool {
    matches!(
        (a, b),
        (b'A', b'T') | (b'T', b'A') | (b'G', b'C') | (b'C', b'G') | (b'G', b'T') | (b'T', b'G')
    )
}

/// Energy of closing a hairpin loop between `i` and `j`.
fn hairpin_loop(s: &[u8], i: usize, j: usize) -> Option<(f64, f64)> {
    let n = j - i - 1;
    if n < 3 {
        return None;
    }
    let (mut dh, mut ds) = thermo::loop_hs(Loop::Hairpin, n)?;
    if n == 3 && matches!((s[i], s[j]), (b'A', b'T') | (b'T', b'A')) {
        // Equation 8: a loop of three closed by an A–T pair costs more. The
        // penalty is a free energy, and loops carry no enthalpy, so it goes
        // in as entropy at 37 °C like the rest of the loop.
        ds += -thermo::CLOSING_AT_PENALTY * 1000.0 / thermo::T37;
    }
    // The first unpaired base on each side stacks against the closing pair.
    //
    // **Including at a loop of three**, which is a deliberate departure from
    // Equation 8, where the terminal mismatch appears only from four bases
    // up. Primer3 applies it to triloops, and the difference is not small:
    // for CCCATGAAGACGGTACGC it finds the same two-pair stem round the same
    // three-base loop and gets ΔH -15.8 where leaving the stack out gives
    // -10.6, which is 68 °C against 2 °C — and that primer is one of
    // hundreds reading cold the same way. The paper's own triloop bonuses,
    // which are in supplementary material it does not carry, point the same
    // way: triloops are more stable than their length alone says.
    if let Some((h, sdelta)) = thermo::terminal_mismatch([s[i], s[i + 1]], [s[j], s[j - 1]]) {
        dh += h;
        ds += sdelta;
    }
    Some((dh, ds))
}

/// One pair of a helix, as the two bases that make it plus the two bases
/// lying one step further along each strand — which is everything the loop
/// arithmetic needs to know about it.
///
/// `b` is the partner base. `t_on` and `b_on` are the next bases *towards
/// the loop* on each strand; they are only read when there is a loop to
/// stack against, so `b'.'` stands in where the strand stops.
struct End {
    t: u8,
    b: u8,
    t_on: u8,
    b_on: u8,
}

/// Energy of crossing from one helix end to the next, over `left` unpaired
/// bases on the top strand and `right` on the partner.
///
/// Shared by the hairpin recursion and the dimer one. The two have opposite
/// index arithmetic — a hairpin's partner runs back down the same array
/// while a dimer's runs along another — so what they share is this, stated
/// in bases rather than in positions. One copy of the paper's loop rules,
/// not two.
fn junction(left: usize, right: usize, out: &End, inn: &End) -> Option<(f64, f64)> {
    match (left, right) {
        // Straight stack, no unpaired bases.
        (0, 0) => thermo::step([out.t, inn.t], [out.b, inn.b]),
        // A bulge on one side only.
        (0, n) | (n, 0) => {
            let (mut dh, mut ds) = thermo::loop_hs(Loop::Bulge, n)?;
            if n == 1 {
                // The paper is explicit: across a bulge of one, the pairs
                // either side still stack as though it were not there.
                let (h, sd) = thermo::step([out.t, inn.t], [out.b, inn.b])?;
                dh += h;
                ds += sd;
            }
            Some((dh, ds))
        }
        // An internal loop on both sides.
        (1, 1) => {
            // If the two bases facing each other across this "loop" can
            // pair, it is not a loop: it is a base pair, and the path that
            // goes through it as one is the same structure. Both come out
            // at exactly the same energy — the two steps below *are* the
            // two stacks either side of that pair — so the search would
            // otherwise have two descriptions of one molecule and report
            // whichever it reached first. It reported the one that pairs
            // fewer bases: a perfect 16-base duplex came out as eleven
            // pairs with five "mismatches" in it, every one of them a
            // Watson–Crick pair. Refusing it here leaves the stacking path
            // to describe it, which is the honest description.
            if can_pair(out.t_on, out.b_on) {
                return None;
            }
            // The paper: an internal loop of two is a single mismatch, and
            // is taken from the mismatch parameters rather than the loop
            // table. Both steps across it are mismatched.
            let (h1, s1) = thermo::step([out.t, out.t_on], [out.b, out.b_on])?;
            let (h2, s2) = thermo::step([inn.t_on, inn.t], [inn.b_on, inn.b])?;
            Some((h1 + h2, s1 + s2))
        }
        (a, b) => {
            let (mut dh, mut ds) = thermo::loop_hs(Loop::Internal, a + b)?;
            // Asymmetric loops are less stable than symmetric ones of the
            // same size, by a flat amount per base of difference.
            let asym = thermo::ASYMMETRY_PER_BASE * a.abs_diff(b) as f64;
            ds += -asym * 1000.0 / thermo::T37;
            // Each closing pair stacks against the first unpaired base.
            if let Some((h, sd)) = thermo::terminal_mismatch([out.t, out.t_on], [out.b, out.b_on]) {
                dh += h;
                ds += sd;
            }
            if let Some((h, sd)) = thermo::terminal_mismatch([inn.b, inn.b_on], [inn.t, inn.t_on]) {
                dh += h;
                ds += sd;
            }
            Some((dh, ds))
        }
    }
}

/// Energy of going from the pair `(i, j)` in to the pair `(k, l)`, with
/// whatever unpaired bases lie between them on each side.
fn between(s: &[u8], i: usize, j: usize, k: usize, l: usize) -> Option<(f64, f64)> {
    junction(
        k - i - 1,
        j - l - 1,
        &End { t: s[i], b: s[j], t_on: s[i + 1], b_on: s[j - 1] },
        &End { t: s[k], b: s[l], t_on: s[k - 1], b_on: s[l + 1] },
    )
}

/// The most stable hairpin this strand can make, or `None` if it can make
/// none at all.
///
/// The index arithmetic below is the point rather than an accident: `v` is a
/// triangular table over *pairs* of positions, and iterating it by value
/// would mean giving up the only thing that makes the recursion work, which
/// is that `v[k][l]` for a shorter span is already solved.
#[allow(clippy::needless_range_loop)]
pub fn hairpin(seq: &[u8]) -> Option<Hairpin> {
    let s = dna::clean(seq);
    let n = s.len();
    if n < 5 {
        return None;
    }

    // v[i][j] = (ΔH, ΔS, how it was reached) for the best structure closed
    // by i pairing with j. `None` where that pair closes nothing.
    #[derive(Clone, Copy)]
    enum From {
        Loop,
        Inner(usize, usize),
    }
    let mut v: Vec<Vec<Option<(f64, f64, From)>>> = vec![vec![None; n]; n];

    // Shortest spans first, so the inner pair is always already solved.
    for span in 4..n {
        for i in 0..n - span {
            let j = i + span;
            if !can_pair(s[i], s[j]) {
                continue;
            }
            let mut best: Option<(f64, f64, From)> = None;
            let consider = |dh: f64, ds: f64, how: From, best: &mut Option<(f64, f64, From)>| {
                let dg = thermo::dg37(dh, ds);
                if best.is_none_or(|(bh, bs, _)| dg < thermo::dg37(bh, bs)) {
                    *best = Some((dh, ds, how));
                }
            };

            if let Some((dh, ds)) = hairpin_loop(&s, i, j) {
                consider(dh, ds, From::Loop, &mut best);
            }
            // Every inner pair within reach, which covers stacking (k = i+1,
            // l = j-1), bulges and internal loops in one sweep.
            for k in i + 1..j {
                if k - i - 1 > MAX_LOOP {
                    break;
                }
                for l in (k + 4..j).rev() {
                    if (k - i - 1) + (j - l - 1) > MAX_LOOP {
                        continue;
                    }
                    let Some((idh, ids, _)) = v[k][l] else { continue };
                    let Some((bdh, bds)) = between(&s, i, j, k, l) else { continue };
                    consider(idh + bdh, ids + bds, From::Inner(k, l), &mut best);
                }
            }
            v[i][j] = best;
        }
    }

    // The best structure anywhere in the strand, by free energy at 37 °C.
    //
    // Not by melting temperature, although that is the number reported:
    // Tm is ΔH/ΔS, so a structure whose entropy happens to come out near
    // zero reports an enormous one. Choosing on it put a fold at 35,000 °C
    // at the top of the list. Free energy is what the recursion adds up and
    // what stays finite.
    //
    // The bases just outside the outermost pair stack onto it — a dangling
    // end is worth real stability, sometimes most of a base pair — so they
    // are counted here, where it is known which pair is outermost.
    let mut found: Option<(f64, f64, usize, usize)> = None;
    for i in 0..n {
        for j in i + 4..n {
            let Some((dh, ds, _)) = v[i][j] else { continue };
            let (mut dh, mut ds) = (dh, ds);
            // With a base on both sides the two do not act independently:
            // they face each other across the helix end, which is a terminal
            // stack and is measured as one thing. Adding two separate
            // dangles instead over-rated the end and pushed Ori 5 °C above
            // Primer3 on the median, flagging primers people run every day.
            let flank = match (i > 0, j + 1 < n) {
                (true, true) => thermo::terminal_mismatch([s[i - 1], s[i]], [s[j + 1], s[j]]),
                (true, false) => thermo::dangling([s[i - 1], s[i]], [b'.', s[j]]),
                (false, true) => thermo::dangling([s[i], s[j + 1]], [s[j], b'.']),
                (false, false) => None,
            };
            if let Some((h, sd)) = flank {
                dh += h;
                ds += sd;
            }
            let dg = thermo::dg37(dh, ds);
            if found.is_none_or(|(bh, bs, _, _)| dg < thermo::dg37(bh, bs)) {
                found = Some((dh, ds, i, j));
            }
        }
    }
    let (dh, ds, i0, j0) = found?;
    // A structure whose free energy is unfavourable at 37 °C is still a
    // structure, and still has a melting temperature: ΔG°37 and Tm rank
    // structures differently, because Tm is ΔH/ΔS and does not care how the
    // two trade off at one particular temperature. Refusing these was worth
    // 641 of the hairpins Primer3 finds above 40 °C that Ori was reporting
    // as nothing at all — Primer3 itself reports hairpins at ΔG +0.19 with
    // a melting temperature of 35 °C. Whether a structure is worth warning
    // about is a question for the caller, with the temperature in hand.

    // Walk the choices back out into the list of pairs.
    let mut pairs = Vec::new();
    let (mut i, mut j) = (i0, j0);
    loop {
        pairs.push((i, j));
        match v[i][j] {
            Some((_, _, From::Inner(k, l))) => {
                i = k;
                j = l;
            }
            _ => break,
        }
    }

    Some(Hairpin {
        pairs,
        dh,
        ds,
        dg37: thermo::dg37(dh, ds),
        tm: thermo::unimolecular_tm(dh, ds)?,
    })
}

/// Two primers annealed to each other — two copies of one
/// ([`self_dimer`]), or a forward and a reverse ([`cross_dimer`]).
///
/// Every position is in its own strand's 5′→3′ numbering, both sides, so
/// they read the way a user reads the primer they ordered. A pair
/// `(t, p)` means base `t` of the first primer against base `p` of the
/// second — and `p` counts *down* as `t` counts up, because the two lie
/// antiparallel.
#[derive(Debug, Clone, PartialEq)]
pub struct Dimer {
    /// The base pairs, from the first primer's 5′ end onwards.
    pub pairs: Vec<(usize, usize)>,
    /// ΔH kcal/mol and ΔS cal/(mol·K) of the whole structure.
    pub dh: f64,
    pub ds: f64,
    /// Free energy at 37 °C, kcal/mol. Negative is stable.
    pub dg37: f64,
    /// Where it melts, °C — by the *two-strand* equation, because two
    /// molecules have to find each other. Carries the concentration that
    /// implies, unlike a hairpin.
    pub tm: f64,
    /// Is a 3′ end inside the duplex?
    ///
    /// This is the question, not the stability. A dimer that merely ties up
    /// primer costs yield; one that pairs a 3′ end is a *template*, and the
    /// polymerase extends the two primers into each other. That product then
    /// amplifies on its own for the rest of the run, and it is short, so it
    /// out-competes the thing being made.
    pub extends: bool,
}

impl Dimer {
    /// How many bases are actually paired. Not the same as the span: a
    /// dimer may be several short helices with loops between them, which is
    /// how most real ones look.
    pub fn paired(&self) -> usize {
        self.pairs.len()
    }

    /// The stretch of the top copy the structure covers, inclusive.
    pub fn top(&self) -> Option<(usize, usize)> {
        Some((self.pairs.first()?.0, self.pairs.last()?.0))
    }

    /// The stretch of the other copy it covers, inclusive. Reported 5′→3′
    /// like everything else, so `partner().0` is the *last* pair's partner
    /// index.
    pub fn partner(&self) -> Option<(usize, usize)> {
        Some((self.pairs.last()?.1, self.pairs.first()?.1))
    }

    /// The helices, each a run of consecutive pairs with nothing unpaired
    /// inside it: `(top start, partner start counting down, length)`.
    ///
    /// What the drawing is made of, and what makes a dimer legible — "four
    /// 4-base helices" is a different thing from "16 bases paired".
    pub fn helices(&self) -> Vec<(usize, usize, usize)> {
        let mut out: Vec<(usize, usize, usize)> = Vec::new();
        for &(t, p) in &self.pairs {
            match out.last_mut() {
                Some(h) if h.0 + h.2 == t && h.2 + p == h.1 => h.2 += 1,
                _ => out.push((t, p, 1)),
            }
        }
        out
    }
}

/// Where a self-dimer is worth speaking up about, °C.
///
/// **Calibrated, not chosen** — `tools/dimer_check.py` sweeps it against
/// Primer3's `calc_homodimer` the way [`WORTH_WARNING_C`] was swept against
/// `calc_hairpin`. The rule that set the hairpin threshold does not settle
/// this one on its own: *no* everyday primer is flagged at any threshold
/// down to 30 °C, because the end stacks that make Ori agree with Primer3
/// also keep the everyday primers' own dimers cold. So the tie-break is
/// the false-alarm rate, which is what a screen's credibility is made of.
///
/// At 35 °C Ori stays quiet on 6% of the dimers Primer3 puts above 40 °C —
/// better than the 12% accepted for hairpins — and speaks up on 0.6% of
/// 6,641 arbitrary primers out of the sample plasmids. Dropping to 30 °C
/// buys the last 6% for six times the noise (3.6%), which is the trade that
/// gets a warning ignored.
pub const DIMER_WORTH_WARNING_C: f64 = 35.0;

/// How close to the 3′ end a pair has to be for the dimer to count as
/// extendable. A polymerase needs the last base paired to start; one
/// unpaired base at the end is a frayed terminus a polymerase still gets
/// hold of, and past that it does not.
pub const EXTENDS_REACH: usize = 2;

/// The most stable way two copies of this primer can anneal to each other.
///
/// # What it searches
///
/// Every structure the two copies can make as a **chain of helices with
/// bulges and internal loops between them** — the same loop rules the
/// hairpin recursion uses, through [`junction`], but between two molecules
/// instead of within one.
///
/// Searching only *one* contiguous duplex is not enough, and that is
/// measured rather than assumed: that model stayed quiet on 75% of the
/// dimers Primer3 puts above 40 °C, because the hot ones are rarely one
/// helix. `GCCCCGTGGCCGGGGGAC` dimerises as four separate four-base
/// helices with a base or two unpaired between them, and reading it as its
/// best single helix put it at 2 °C against Primer3's 41 °C. The first
/// model was thrown away rather than shipped, which is the same thing that
/// happened to the first hairpin model for the same reason.
///
/// Ranked by free energy at 37 °C, never by melting temperature: Tm is
/// ΔH/ΔS and a structure whose entropy comes out near zero reports an
/// enormous one, which is the mistake that put a hairpin at 35,000 °C at
/// the top of the list.
///
/// **Multibranch structures are still left out** — three or more helices
/// meeting at one loop — as is any pairing *within* either copy while they
/// are annealed to each other. Both make Ori read a structure as less
/// stable than it is, which costs silence rather than a wrong answer.
/// `tools/dimer_check.py` measures how much silence.
///
/// `None` when the two copies cannot pair at all.
pub fn self_dimer(seq: &[u8]) -> Option<Dimer> {
    self_dimer_at(seq, crate::primer::TmConditions::default())
}

/// The most stable way *two different* primers anneal to each other — the
/// forward against the reverse, which is what a PCR pair actually risks,
/// since those two are the ones in the tube together.
///
/// Same search as [`self_dimer`]; the partner is simply another sequence.
/// The first returned position is in `a`'s numbering and the second in
/// `b`'s.
///
/// Worth saying what this is *not* for: a sequencing walk. Those primers
/// never meet — one primer goes in each reaction — so a cross-dimer between
/// two of them means nothing, and reporting one would be inventing a
/// problem. See [`concerns_for_pair`].
pub fn cross_dimer(a: &[u8], b: &[u8], cond: crate::primer::TmConditions) -> Option<Dimer> {
    dimer_at(a, b, cond)
}

/// Which end of a dimer's duplex is being closed off: the one towards the
/// top strand's 5′ end, or the one towards its 3′ end.
#[derive(Clone, Copy, PartialEq)]
enum Side {
    Outer,
    Inner,
}

/// What hangs off one end of a dimer's duplex.
///
/// A base sitting just outside the last pair still stacks on it, and it is
/// worth real stability — a dangling purine can be most of a base pair.
/// Leaving these out is why Ori first read every dimer about 14 °C colder
/// than Primer3 did.
///
/// With a base on *both* strands the two do not act independently: they
/// face each other across the helix end, which is one terminal stack and is
/// measured as one thing. This is the same correction the hairpin search
/// needed, and getting it wrong in the other direction — two separate
/// dangling ends — over-rates the end by about 5 °C.
///
/// `(0.0, 0.0)` where the strands both stop, which is a blunt end with
/// nothing to stack.
fn flank(s: &[u8], r: &[u8], i: usize, j: usize, side: Side) -> (f64, f64) {
    // The next base along each strand, going *out* of the duplex. The two
    // strands are not the same length once the primers differ, so each one
    // is asked about its own end.
    let (t_out, b_out) = match side {
        Side::Outer => (i.checked_sub(1), j.checked_sub(1)),
        Side::Inner => (
            (i + 1 < s.len()).then_some(i + 1),
            (j + 1 < r.len()).then_some(j + 1),
        ),
    };
    // Both arrays are written in their own reading order — 5′→3′ for the
    // top, and `r` is already 3′→5′ — and position 0 faces position 0, the
    // same convention `thermo::step` and `thermo::duplex` are indexed by.
    // So the `.` standing for a strand that has stopped goes in the slot
    // *facing* the base that hangs over, not wherever it fits.
    let found = match (side, t_out, b_out) {
        (Side::Outer, Some(a), Some(b)) => {
            thermo::terminal_mismatch([s[a], s[i]], [r[b], r[j]])
        }
        (Side::Outer, Some(a), None) => thermo::dangling([s[a], s[i]], [b'.', r[j]]),
        (Side::Outer, None, Some(b)) => thermo::dangling([b'.', s[i]], [r[b], r[j]]),
        (Side::Inner, Some(a), Some(b)) => {
            thermo::terminal_mismatch([s[i], s[a]], [r[j], r[b]])
        }
        (Side::Inner, Some(a), None) => thermo::dangling([s[i], s[a]], [r[j], b'.']),
        (Side::Inner, None, Some(b)) => thermo::dangling([s[i], b'.'], [r[j], r[b]]),
        (_, None, None) => None,
    };
    found.unwrap_or((0.0, 0.0))
}

/// [`self_dimer`] at stated salt and primer concentration, which matter here
/// in a way they do not for a hairpin: two molecules have to meet.
pub fn self_dimer_at(seq: &[u8], cond: crate::primer::TmConditions) -> Option<Dimer> {
    dimer_at(seq, seq, cond)
}

/// The search behind both [`self_dimer`] and [`cross_dimer`]: the most
/// stable way the primer `a` anneals to the primer `b`.
///
/// Two copies of one primer is the case where `b` is `a`, and nothing in
/// here knows the difference — which is the reason the self-dimer search
/// could be generalised in an afternoon rather than written twice.
pub fn dimer_at(a: &[u8], b: &[u8], cond: crate::primer::TmConditions) -> Option<Dimer> {
    let s = dna::clean(a);
    let other = dna::clean(b);
    let n = s.len();
    let m = other.len();
    if n < 2 || m < 2 {
        return None;
    }
    // The partner molecule, written 3′→5′ so that it faces `s` the way
    // `thermo::duplex` wants its bottom strand. It is the partner's own
    // sequence *reversed* — not reverse-complemented — because turning a
    // molecule round is what reversing does, and complementing it would be
    // inventing a second molecule.
    let r: Vec<u8> = other.iter().rev().copied().collect();

    // How a pair was arrived at: the first of its helix, or in from an
    // earlier pair.
    #[derive(Clone, Copy)]
    enum From {
        Start,
        After(usize, usize),
    }
    // d[i][j] = the best structure whose innermost pair is top `i` against
    // partner `j` (in the reversed array `r`), as (ΔH, ΔS) *without* the
    // closing penalty at the inner end — that is added when the structure
    // is finished, so one table serves every place it could end.
    let mut d: Vec<Vec<Option<(f64, f64, From)>>> = vec![vec![None; m]; n];

    let mut best: Option<(f64, f64, usize, usize)> = None;
    for i in 0..n {
        for j in 0..m {
            if !can_pair(s[i], r[j]) {
                continue;
            }
            // Starting a structure here: the duplex's outer end, which
            // carries the same initiation penalty `thermo::duplex` puts on
            // the first base pair of a plain duplex, plus whatever hangs
            // off that end.
            let (h0, s0) = crate::primer::terminal(s[i]);
            let (fh, fs) = flank(&s, &r, i, j, Side::Outer);
            let mut cell: Option<(f64, f64, From)> = Some((h0 + fh, s0 + fs, From::Start));
            let consider = |dh: f64, ds: f64, how: From, cell: &mut Option<(f64, f64, From)>| {
                let dg = thermo::dg37(dh, ds);
                if cell.is_none_or(|(bh, bs, _)| dg < thermo::dg37(bh, bs)) {
                    *cell = Some((dh, ds, how));
                }
            };
            // Coming in from an earlier pair, over whatever is unpaired
            // between the two.
            for k in i.saturating_sub(MAX_LOOP + 1)..i {
                let left = i - k - 1;
                for l in j.saturating_sub(MAX_LOOP + 1 - left)..j {
                    let right = j - l - 1;
                    if left + right > MAX_LOOP {
                        continue;
                    }
                    let Some((kdh, kds, _)) = d[k][l] else { continue };
                    // `t_on`/`b_on` are the bases facing the loop, and are
                    // only read when there is a loop; `k + 1`/`l + 1` are in
                    // range whenever there is.
                    let out = End {
                        t: s[k],
                        b: r[l],
                        t_on: s[(k + 1).min(n - 1)],
                        b_on: r[(l + 1).min(m - 1)],
                    };
                    let inn = End {
                        t: s[i],
                        b: r[j],
                        t_on: s[i.saturating_sub(1)],
                        b_on: r[j.saturating_sub(1)],
                    };
                    let Some((jdh, jds)) = junction(left, right, &out, &inn) else { continue };
                    consider(kdh + jdh, kds + jds, From::After(k, l), &mut cell);
                }
            }
            d[i][j] = cell;
            // Finishing here: close the inner end and see whether this is
            // the most stable thing the two primers do.
            if let Some((dh, ds, _)) = cell {
                let (h1, s1) = crate::primer::terminal(s[i]);
                let (fh, fs) = flank(&s, &r, i, j, Side::Inner);
                let (dh, ds) = (dh + h1 + fh, ds + s1 + fs);
                // A lone base pair is not a structure; nothing stacks.
                if matches!(cell, Some((_, _, From::Start))) {
                    continue;
                }
                let dg = thermo::dg37(dh, ds);
                if best.is_none_or(|(bh, bs, _, _)| dg < thermo::dg37(bh, bs)) {
                    best = Some((dh, ds, i, j));
                }
            }
        }
    }

    let (dh, ds, i0, j0) = best?;
    // Walk the choices back out into the list of pairs, nearest the top
    // strand's 5′ end first.
    let mut pairs = Vec::new();
    let (mut i, mut j) = (i0, j0);
    loop {
        // Partner positions back in its own 5′→3′ numbering: `r[k]` is
        // `s[n - 1 - k]`.
        pairs.push((i, m - 1 - j));
        match d[i][j] {
            Some((_, _, From::After(k, l))) => {
                i = k;
                j = l;
            }
            _ => break,
        }
    }
    pairs.reverse();

    // A dimer melts by the two-strand equation — two molecules have to find
    // each other, so how much primer is in the tube matters, which is the
    // thing that makes this different from a hairpin. `n` is the number of
    // base pairs for the salt correction, and the span is handed over so
    // that a duplex which is its own reverse complement gets the symmetry
    // convention it is owed.
    let span = (pairs.first()?.0, pairs.last()?.0);
    let tm = crate::primer::tm_from(dh, ds, pairs.len(), &s[span.0..=span.1], cond)?;

    // Either primer's own 3′ end counts, and they are not the same length
    // once the two are different primers.
    let extends = pairs
        .iter()
        .any(|&(t, p)| t + EXTENDS_REACH > n - 1 || p + EXTENDS_REACH > m - 1);

    Some(Dimer { pairs, dh, ds, dg37: thermo::dg37(dh, ds), tm, extends })
}

/// One thing worth saying about a primer, and how much it matters.
#[derive(Debug, Clone, PartialEq)]
pub struct Line {
    /// The sentence.
    pub text: String,
    /// Does this stop the polymerase, or make it copy the wrong thing?
    ///
    /// The distinction is the whole use of the warning. A structure away
    /// from the 3′ end costs some yield and a scientist may well order the
    /// primer anyway; one over the 3′ end means the reaction cannot start,
    /// or starts on the primer itself. Drawing both the same colour wastes
    /// the difference.
    pub serious: bool,
}

impl Line {
    fn serious(text: String) -> Self {
        Self { text, serious: true }
    }

    /// Something that costs yield rather than giving the wrong answer.
    fn costly(text: String) -> Self {
        Self { text, serious: false }
    }
}

/// What is worth saying to somebody about to order this primer.
///
/// Empty when there is nothing to say, which is **not** the same as the
/// primer being fine — see [`WORTH_WARNING_C`]. Everything built on this
/// has to keep that distinction: Ori reports structures it finds and stays
/// quiet otherwise, and the quiet is not a verdict.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Concerns {
    /// A fold back on itself, if one holds past [`WORTH_WARNING_C`] — or
    /// past the lower [`OVER_THREE_PRIME_WARNING_C`], where it sits over
    /// the 3′ end.
    pub hairpin: Option<Hairpin>,
    /// Two copies annealed to each other, if one holds past
    /// [`DIMER_WORTH_WARNING_C`].
    pub dimer: Option<Dimer>,
}

impl Concerns {
    /// Is there anything to say at all?
    pub fn any(&self) -> bool {
        self.hairpin.is_some() || self.dimer.is_some()
    }

    /// Does anything here stop the polymerase starting — a fold over the 3′
    /// end, or a dimer with a 3′ end in it? The other kind costs yield; this
    /// kind makes the wrong product.
    pub fn blocks_the_three_prime_end(&self, len: usize) -> bool {
        self.hairpin.as_ref().is_some_and(|h| h.covers_three_prime(len, EXTENDS_REACH))
            || self.dimer.as_ref().is_some_and(|d| d.extends)
    }

    /// One sentence per concern, worst first — what it is, how warm it
    /// survives, and *what goes wrong*, which is the part a number alone
    /// does not carry.
    ///
    /// `len` is the primer's length, needed to say whether a fold sits over
    /// the 3′ end.
    pub fn lines(&self, len: usize) -> Vec<Line> {
        let mut out: Vec<Line> = Vec::new();
        if let Some(d) = &self.dimer {
            let bp = d.paired();
            if d.extends {
                out.push(Line::serious(format!(
                    "Two copies anneal to each other with a 3′ end inside the duplex \
                     ({bp} bp, still annealed at {:.0} °C). Each copy is then a template \
                     for the other, and the short product that makes amplifies on its own.",
                    d.tm
                )));
            } else {
                out.push(Line::costly(format!(
                    "Two copies anneal to each other ({bp} bp, still annealed at {:.0} °C), \
                     which ties up primer without making anything.",
                    d.tm
                )));
            }
        }
        if let Some(h) = &self.hairpin {
            let bp = h.pairs.len();
            if h.covers_three_prime(len, EXTENDS_REACH) {
                out.push(Line::serious(format!(
                    "Folds back on itself over its own 3′ end ({bp} bp stem round a {} \
                     base loop, still folded at {:.0} °C), so the polymerase has nothing \
                     to start from.",
                    h.loop_len(),
                    h.tm
                )));
            } else {
                out.push(Line::costly(format!(
                    "Folds back on itself ({bp} bp stem round a {} base loop, still folded \
                     at {:.0} °C), which keeps some of the primer out of the reaction.",
                    h.loop_len(),
                    h.tm
                )));
            }
        }
        // Worst first: something that stops the polymerase, or turns the
        // primer into its own template, beats anything that merely costs
        // yield. A stable sort keeps the dimer ahead of the fold within a
        // rank, because the dimer makes a wrong product and the fold only
        // withholds primer.
        out.sort_by_key(|l| !l.serious);
        out
    }
}

/// Everything worth saying about one primer: does it fold, and do two
/// copies of it anneal to each other, at the thresholds those two questions
/// were each calibrated at.
///
/// This is the one place the thresholds are applied, so that no caller can
/// turn Ori's silence into "this primer is fine".
pub fn concerns(seq: &[u8], cond: crate::primer::TmConditions) -> Concerns {
    Concerns {
        // Which threshold a fold is held to depends on where it sits: over
        // the 3′ end it decides whether the primer works, anywhere else it
        // only costs yield. See the two constants.
        hairpin: hairpin(seq).filter(|h| {
            let warn = if h.covers_three_prime(seq.len(), EXTENDS_REACH) {
                OVER_THREE_PRIME_WARNING_C
            } else {
                WORTH_WARNING_C
            };
            h.tm >= warn
        }),
        dimer: self_dimer_at(seq, cond).filter(|d| d.tm >= DIMER_WORTH_WARNING_C),
    }
}

/// What is worth saying about *the pair* — the forward primer against the
/// reverse one, which neither primer's own [`concerns`] can see.
///
/// This is the structure a PCR pair is most often killed by, and it is a
/// question about a tube rather than about a primer: it only means anything
/// where the two are in the same reaction. A sequencing walk's primers each
/// go in a tube of their own and never meet, so asking this of them would
/// be inventing a problem, and Ori does not.
///
/// `None` when there is nothing to say, which is not the same as the pair
/// being fine — the same rule as everywhere else here.
pub fn concerns_for_pair(
    a: &[u8],
    b: &[u8],
    cond: crate::primer::TmConditions,
) -> Option<Line> {
    let d = cross_dimer(a, b, cond).filter(|d| d.tm >= DIMER_WORTH_WARNING_C)?;
    let bp = d.paired();
    Some(if d.extends {
        Line::serious(format!(
            "The two primers anneal to each other with a 3′ end inside the duplex \
             ({bp} bp, still annealed at {:.0} °C). They copy each other instead of the \
             template, and the short product that makes amplifies on its own.",
            d.tm
        ))
    } else {
        Line::costly(format!(
            "The two primers anneal to each other ({bp} bp, still annealed at {:.0} °C), \
             which takes both of them out of the reaction.",
            d.tm
        ))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A strand written to fold: two arms that are each other's reverse
    /// complement with a loop between them.
    #[test]
    fn a_strand_built_to_fold_folds() {
        let h = hairpin(b"GCGCGCATTTTTGCGCGC").expect("this folds");
        assert!(h.dg37 < -3.0, "a six-pair GC stem is stable: {}", h.dg37);
        assert!(h.tm > 40.0, "and holds together warm: {} °C", h.tm);
        assert!(h.pairs.len() >= 5, "{:?}", h.pairs);
        // Every reported pair really is a pair.
        let s = b"GCGCGCATTTTTGCGCGC";
        for &(i, j) in &h.pairs {
            assert!(can_pair(s[i], s[j]), "{i}/{j} is not a pair");
            assert!(i < j);
        }
    }

    /// The pairs have to nest: a structure where one pair crosses another is
    /// not something DNA does, and a search that returned one would be
    /// reporting an impossible shape.
    #[test]
    fn the_pairs_nest() {
        for seq in [
            &b"GCGCGCATTTTTGCGCGC"[..],
            &b"ATGACCATGATTACGCCAAGC"[..],
            &b"GGGGCCTTTTGGCCCCAAAAAAGCGCTTTTTTGCGC"[..],
            &b"AGGCCGCCTCGGCCTCTGAGCTATT"[..],
        ] {
            let Some(h) = hairpin(seq) else { continue };
            for w in h.pairs.windows(2) {
                let ((i, j), (k, l)) = (w[0], w[1]);
                assert!(i < k && k < l && l < j, "{:?} does not nest in {:?}", w[1], w[0]);
            }
        }
    }

    /// A strand with no way to pair with itself has no hairpin, and saying
    /// it has one would be inventing a structure.
    #[test]
    fn a_strand_that_cannot_pair_has_no_hairpin() {
        assert!(hairpin(b"AAAAAAAAAAAAAAAAAAAA").is_none());
        assert!(hairpin(b"ACACACAC").is_none() || hairpin(b"ACACACAC").unwrap().dg37 < 0.0);
        // Too short to turn at all.
        assert!(hairpin(b"GCGC").is_none());
    }

    /// A loop of three is the tightest turn there is; nothing may be
    /// reported that turns in less.
    #[test]
    fn no_loop_is_tighter_than_three() {
        for seq in [
            &b"GCGCGCATTTTTGCGCGC"[..],
            &b"GGGGCCTTTTGGCCCCAAAAAAGCGCTTTTTTGCGC"[..],
            &b"CCCCCCAAACCCCCC"[..],
            &b"AGGCCGCCTCGGCCTCTGAGCTATT"[..],
        ] {
            let Some(h) = hairpin(seq) else { continue };
            let (i, j) = h.innermost().unwrap();
            let loop_len = j - i - 1;
            assert!(loop_len >= 3, "{seq:?} turns in {loop_len} bases");
        }
    }

    /// Stability and melting temperature have to tell the same story: the
    /// more stable of two structures is the one still folded when it is warm.
    #[test]
    fn the_stabler_hairpin_is_the_one_that_survives_heating() {
        let strong = hairpin(b"GCGCGCATTTTTGCGCGC").expect("strong");
        let weak = hairpin(b"ATATATATTTTTATATAT").expect("weak");
        assert!(strong.dg37 < weak.dg37, "{} vs {}", strong.dg37, weak.dg37);
        assert!(strong.tm > weak.tm, "{} vs {}", strong.tm, weak.tm);
    }

    /// Whether the 3′ end is held down is the question the whole thing is
    /// for, so it is asked of a case built to answer it either way.
    #[test]
    fn a_fold_over_the_three_prime_end_is_recognised_as_one() {
        // The last bases are in the stem.
        let over = hairpin(b"AAAAAAAAAAGCGCGCTTTTTGCGCGC").expect("folds at the 3′ end");
        assert!(over.covers_three_prime(27, 3), "{:?}", over.pairs);
        // And one whose stem is nowhere near it.
        let away = hairpin(b"GCGCGCTTTTTGCGCGCAAAAAAAAAAAAAAAA").expect("folds at the 5′ end");
        assert!(!away.covers_three_prime(33, 3), "{:?}", away.pairs);
    }

    /// Every pair a dimer reports has to be a pairing the two copies can
    /// really make, and the pairs have to run *opposite* ways along the two
    /// strands, because that is what antiparallel means. Reporting the
    /// partner's numbering the right way up would draw the duplex
    /// backwards, and the drawing is the whole output.
    #[test]
    fn the_pairs_run_opposite_ways_and_are_all_real() {
        let mut checked = 0;
        for seq in [
            &b"GCGCGCGCGCGCGCGC"[..],
            &b"ATGACCATGATTACGCCAAGC"[..],
            &b"AAAAAGCGCGCGCGC"[..],
            &b"GGGGGGGGGGCCCCCCCCCC"[..],
            &b"TTGTGAGCGGATAACAATTTC"[..],
            &b"GCCCCGTGGCCGGGGGAC"[..],
        ] {
            let Some(d) = self_dimer(seq) else { continue };
            let s = dna::clean(seq);
            assert!(d.paired() >= 2, "{seq:?}: a lone pair is not a structure");
            for &(t, p) in &d.pairs {
                assert!(t < s.len() && p < s.len(), "{seq:?}: {t}/{p} is off the end");
                assert!(
                    can_pair(s[t], s[p]),
                    "{seq:?}: {t}/{p} is {}/{}, which do not pair",
                    s[t] as char,
                    s[p] as char
                );
            }
            for w in d.pairs.windows(2) {
                assert!(w[0].0 < w[1].0, "the top strand runs 5′→3′: {:?}", d.pairs);
                assert!(w[0].1 > w[1].1, "the partner runs the other way: {:?}", d.pairs);
            }
            checked += 1;
        }
        assert!(checked >= 5, "only {checked} dimers were checked");
    }

    /// A real dimer is usually several short helices with a base or two
    /// unpaired between them, not one long run — and a model that could
    /// only see one run stayed quiet on three quarters of the dimers
    /// Primer3 finds. This is the case that measurement turned up, so it is
    /// the case that is pinned.
    #[test]
    fn a_dimer_can_be_a_chain_of_helices_with_loops_between() {
        let d = self_dimer(b"GCCCCGTGGCCGGGGGAC").expect("this dimerises");
        let helices = d.helices();
        assert!(
            helices.len() >= 3,
            "Primer3 finds four short helices here; Ori found {}: {:?}",
            helices.len(),
            helices
        );
        assert!(d.paired() >= 12, "{} bases paired: {:?}", d.paired(), d.pairs);
        assert!(d.dg37 < -8.0, "and it is stable: {}", d.dg37);
        // Every helix is a run of consecutive pairs on both strands, which
        // is the claim `helices` makes.
        for &(t, p, len) in &helices {
            for x in 0..len {
                assert!(
                    d.pairs.contains(&(t + x, p - x)),
                    "helix {t}/{p}×{len} claims a pair that is not in {:?}",
                    d.pairs
                );
            }
        }
    }

    /// A primer that is its own reverse complement dimerises end to end,
    /// and that is the worst case there is: both 3′ ends are paired, so
    /// each copy is a full-length template for the other.
    #[test]
    fn a_self_complementary_primer_is_the_worst_case() {
        // Its own reverse complement, 16 bases of G/C.
        let d = self_dimer(b"GGGGGGGGCCCCCCCC").expect("this dimerises");
        assert_eq!(d.paired(), 16, "the whole thing pairs: {d:?}");
        assert_eq!(d.helices().len(), 1, "in one helix: {:?}", d.helices());
        assert!(d.extends, "both 3′ ends are in it: {d:?}");
        assert!(d.dg37 < -10.0, "and it is very stable: {}", d.dg37);
    }

    /// A dimer melts by the *two-strand* equation, so unlike a hairpin it
    /// depends on how much primer is in the tube. Using the unimolecular
    /// equation here — or the two-strand one for a hairpin — is not a small
    /// error, and this is what pins the two apart.
    #[test]
    fn a_dimer_cares_how_much_primer_is_in_the_tube() {
        use crate::primer::TmConditions;
        let seq = b"GCGCGCGCGCGCGCGC";
        let dilute =
            self_dimer_at(seq, TmConditions { na_mm: 50.0, primer_nm: 1.0 }).expect("dimer");
        let strong =
            self_dimer_at(seq, TmConditions { na_mm: 50.0, primer_nm: 5000.0 }).expect("dimer");
        assert!(
            strong.tm > dilute.tm + 5.0,
            "more primer, more dimer: {} vs {}",
            strong.tm,
            dilute.tm
        );
        // The stability at 37 °C is a property of the structure and does
        // not move with concentration.
        assert!((strong.dg37 - dilute.dg37).abs() < 1e-9);
    }

    /// The thing worth warning about is a paired 3′ end, not a stable
    /// duplex — so a dimer that ties the two copies together in the middle
    /// and leaves both 3′ ends free must not claim it extends.
    #[test]
    fn a_dimer_away_from_the_three_prime_end_does_not_claim_to_extend() {
        // GC block in the middle, A/T tails either side: the copies meet
        // over the block, and the 3′ ends dangle past it unpaired.
        let d = self_dimer(b"AAAAAGGGGCCCCAAAAA").expect("the block pairs");
        assert!(d.dg37 < -3.0, "it is a real duplex: {}", d.dg37);
        assert!(!d.extends, "but no 3′ end is in it: {d:?}");
    }

    /// Nothing may be invented for a primer whose copies cannot pair.
    #[test]
    fn two_copies_that_cannot_pair_have_no_dimer() {
        assert!(self_dimer(b"AAAAAAAAAAAAAAAAAAAA").is_none());
        assert!(self_dimer(b"A").is_none());
        assert!(self_dimer(b"").is_none());
    }

    /// The positions and the energy have to describe the *same* structure.
    ///
    /// This is the test that interrogates the output rather than the
    /// search: take the two spans as reported, build that duplex from the
    /// sequence with [`thermo::duplex`] — the independently checked path,
    /// held to Biopython by `thermo_check.py` — and insist it comes out at
    /// the energy the search claimed. An off-by-one in turning the
    /// partner's numbering round would pass every other assertion here and
    /// draw the duplex in the wrong place.
    ///
    /// It can only be asked of a dimer with nothing hanging over either
    /// end, since `duplex` knows nothing about dangling bases — so it is
    /// asked of primers that pair over their whole length, and
    /// [`the_overhanging_bases_can_only_add_stability`] covers the rest.
    #[test]
    fn the_energy_belongs_to_the_positions_reported() {
        let mut checked = 0;
        for seq in [&b"GGGGGGGGCCCCCCCC"[..], &b"GGGGGCCCCC"[..], &b"GGGGCCCC"[..]] {
            let d = self_dimer(seq).expect("its own reverse complement dimerises");
            let s = dna::clean(seq);
            assert_eq!(d.helices().len(), 1, "{seq:?}: {:?}", d.helices());
            let (ta, tb) = d.top().expect("a structure has a span");
            let (pa, pb) = d.partner().expect("a structure has a span");
            assert_eq!(
                (ta, tb, pa, pb),
                (0, s.len() - 1, 0, s.len() - 1),
                "{seq:?} pairs over its whole length, so neither end hangs over"
            );
            let top = &s[ta..=tb];
            // The partner, written 3′→5′ to face `top`: its span read
            // backwards from its 3′-most reported base.
            let bottom: Vec<u8> = (pa..=pb).rev().map(|k| s[k]).collect();
            let (dh, ds) = thermo::duplex(top, &bottom)
                .expect("the reported duplex must be one the tables hold");
            assert!(
                (dh - d.dh).abs() < 1e-9 && (ds - d.ds).abs() < 1e-9,
                "{seq:?}: reported ({}, {}) but {:?}/{:?} is ({dh}, {ds})",
                d.dh,
                d.ds,
                std::str::from_utf8(top),
                std::str::from_utf8(&bottom),
            );
            checked += 1;
        }
        assert_eq!(checked, 3);
    }

    /// Bases hanging past the end of the duplex stack onto it, so they can
    /// only make a dimer *more* stable than the bare base pairs — never
    /// less. Leaving them out is what put Ori 14 °C below Primer3 on every
    /// dimer it found; getting their sign or their facing wrong would show
    /// up here as a structure less stable than its own base pairs.
    #[test]
    fn the_overhanging_bases_can_only_add_stability() {
        let mut checked = 0;
        for seq in [
            &b"ATGACCATGATTACGCCAAGC"[..],
            &b"AAAAAGGGGCCCCAAAAA"[..],
            &b"GTAAAACGACGGCCAGT"[..],
            &b"TAATACGACTCACTATAGGG"[..],
            &b"CAGGAAACAGCTATGAC"[..],
            &b"AAAAAAGGGGCCCCAA"[..],
        ] {
            let Some(d) = self_dimer(seq) else { continue };
            if d.helices().len() != 1 {
                continue;
            }
            let s = dna::clean(seq);
            let (ta, tb) = d.top().expect("span");
            let (pa, pb) = d.partner().expect("span");
            let top = &s[ta..=tb];
            let bottom: Vec<u8> = (pa..=pb).rev().map(|k| s[k]).collect();
            let (dh, ds) = thermo::duplex(top, &bottom).expect("a duplex the tables hold");
            let bare = thermo::dg37(dh, ds);
            assert!(
                d.dg37 <= bare + 1e-9,
                "{seq:?}: {} bare, {} with its ends — the ends made it worse",
                bare,
                d.dg37
            );
            // And where something really does hang over, it is worth
            // something: a dangling base is not free.
            if ta > 0 || tb + 1 < s.len() {
                assert!(
                    d.dg37 < bare,
                    "{seq:?}: bases hang over the end and added nothing"
                );
            }
            checked += 1;
        }
        assert!(checked >= 4, "only {checked} dimers were checked");
    }

    /// Silence is not a verdict. A primer people run every day has nothing
    /// said about it, and that must not read as approval anywhere — which
    /// is why `concerns` reports what it found and has no "clean" to
    /// return.
    #[test]
    fn an_everyday_primer_has_nothing_said_about_it() {
        use crate::primer::TmConditions;
        let cond = TmConditions::default();
        for (name, p) in [
            ("M13 -20", &b"GTAAAACGACGGCCAGT"[..]),
            ("M13 reverse", &b"CAGGAAACAGCTATGAC"[..]),
            ("lacZ forward", &b"ATGACCATGATTACGCCAAGC"[..]),
            ("T7", &b"TAATACGACTCACTATAGGG"[..]),
        ] {
            let c = concerns(p, cond);
            assert!(!c.any(), "{name} would be flagged: {:?}", c.lines(p.len()));
            assert!(c.lines(p.len()).is_empty());
            assert!(!c.blocks_the_three_prime_end(p.len()));
        }
    }

    /// The same temperature is worth saying over a 3′ end and not worth
    /// saying anywhere else, because the two folds do different things to
    /// the reaction. Both of these are primers Ori itself designed, and
    /// both fold just over 45 °C — under the threshold a fold that only
    /// costs yield is held to, over the one for a fold that stops the
    /// polymerase starting.
    #[test]
    fn a_fold_over_the_three_prime_end_is_worth_saying_at_a_lower_temperature() {
        use crate::primer::TmConditions;
        let cond = TmConditions::default();

        // 45.6 °C, and it closes over the last bases.
        let blocked = &b"CGTTTTCCGGGACGCCGG"[..];
        let c = concerns(blocked, cond);
        let h = c.hairpin.as_ref().expect("the fold over the 3′ end is reported");
        assert!((45.0..50.0).contains(&h.tm), "{} °C", h.tm);
        assert!(c.blocks_the_three_prime_end(blocked.len()));
        assert!(c.lines(blocked.len())[0].serious);

        // 45.3 °C, and it does not. Nothing is said: Ori is quiet, which
        // is not the same as calling it clean.
        let elsewhere = &b"GGCCGAGCGCAGAAGTGG"[..];
        let raw = hairpin(elsewhere).expect("it does fold");
        assert!((45.0..50.0).contains(&raw.tm), "{} °C", raw.tm);
        assert!(!raw.covers_three_prime(elsewhere.len(), EXTENDS_REACH));
        assert!(concerns(elsewhere, cond).hairpin.is_none());
    }

    /// And a primer that really does dimerise gets told so, in a sentence
    /// that says what goes wrong rather than only how warm it is. The
    /// number on its own does not tell anybody what to do.
    #[test]
    fn a_primer_that_dimerises_is_told_what_goes_wrong() {
        use crate::primer::TmConditions;
        let c = concerns(b"GGGGGGGGCCCCCCCC", TmConditions::default());
        assert!(c.dimer.is_some(), "its own reverse complement must be flagged");
        let lines = c.lines(16);
        assert!(!lines.is_empty());
        let first = &lines[0];
        assert!(first.text.contains("3′ end"), "{first:?}");
        assert!(first.text.contains("template"), "the consequence is missing: {first:?}");
        assert!(first.serious, "a 3′ dimer is not a yield problem: {first:?}");
        assert!(c.blocks_the_three_prime_end(16));
    }

    /// Which primer is handed over first cannot change the answer: there is
    /// one duplex, and calling it `(a, b)` or `(b, a)` is a choice of
    /// description. The energy has to match and the two spans have to swap
    /// — which is the assertion that would catch the partner's numbering
    /// being turned round in only one of the two directions.
    #[test]
    fn a_pair_anneals_the_same_way_round_either_way() {
        use crate::primer::TmConditions;
        let cond = TmConditions::default();
        let mut checked = 0;
        for (a, b) in [
            (&b"GGGGGGGG"[..], &b"CCCCCCCC"[..]),
            (&b"ATGACCATGATTACGCCAAGC"[..], &b"GCTTGGCGTAATCATGGTCAT"[..]),
            (&b"GTAAAACGACGGCCAGT"[..], &b"CAGGAAACAGCTATGAC"[..]),
            (&b"TAATACGACTCACTATAGGG"[..], &b"GGGCCCTATAGTGAGTCGTATTA"[..]),
        ] {
            let Some(there) = cross_dimer(a, b, cond) else { continue };
            let back = cross_dimer(b, a, cond).expect("it anneals both ways round or neither");
            assert!(
                (there.dh - back.dh).abs() < 1e-9 && (there.ds - back.ds).abs() < 1e-9,
                "{:?}: ({}, {}) one way, ({}, {}) the other",
                std::str::from_utf8(a),
                there.dh,
                there.ds,
                back.dh,
                back.ds
            );
            assert_eq!(there.extends, back.extends);
            assert_eq!(there.top(), back.partner(), "the spans do not swap");
            assert_eq!(there.partner(), back.top(), "the spans do not swap");
            checked += 1;
        }
        assert!(checked >= 3, "only {checked} pairs annealed at all");
    }

    /// A forward primer and the reverse complement of its own 5′ end are
    /// the textbook primer-dimer: the two anneal 3′ end to 3′ end and copy
    /// each other. Neither primer's own concerns can see it, which is the
    /// reason the pair is asked about separately.
    #[test]
    fn a_pair_that_copies_itself_is_told_so() {
        use crate::primer::TmConditions;
        let cond = TmConditions::default();
        // The reverse primer's 3′ end is the reverse complement of the
        // forward primer's 3′ end, so the two ends pair.
        let fwd = b"ACGTTGCAGGGGGCCCCGG";
        let rev = b"TTAACCGGATCCGGGGCCCCC";
        let line = concerns_for_pair(fwd, rev, cond).expect("this pair dimerises");
        assert!(line.serious, "a 3′-to-3′ pair is not a yield problem: {line:?}");
        assert!(line.text.contains("The two primers"), "{}", line.text);
        assert!(
            line.text.contains("copy each other"),
            "the consequence is missing: {}",
            line.text
        );
        // And neither primer on its own is the one at fault here.
        assert!(concerns_for_pair(fwd, fwd, cond) != concerns_for_pair(fwd, rev, cond));
    }

    /// The everyday pairs go in a tube together every day, so they must be
    /// quiet — and the M13 pair especially, since it is the pair most
    /// sequencing in the world is done with.
    #[test]
    fn the_everyday_pairs_are_left_alone() {
        use crate::primer::TmConditions;
        let cond = TmConditions::default();
        for (name, a, b) in [
            ("M13", &b"GTAAAACGACGGCCAGT"[..], &b"CAGGAAACAGCTATGAC"[..]),
            (
                "lacZ",
                &b"ATGACCATGATTACGCCAAGC"[..],
                &b"TTGTGAGCGGATAACAATTTC"[..],
            ),
            (
                "T7/SP6",
                &b"TAATACGACTCACTATAGGG"[..],
                &b"ATTTAGGTGACACTATAG"[..],
            ),
        ] {
            assert!(
                concerns_for_pair(a, b, cond).is_none(),
                "the {name} pair is run every day and was flagged: {:?}",
                concerns_for_pair(a, b, cond)
            );
        }
    }

    /// A short stem that holds together warm is the model's real answer,
    /// not a slip — two base pairs round a three-base loop is genuinely
    /// stable, and it is the case Primer3 agreed about. So the sentence has
    /// to carry the loop as well as the stem, or the number beside it reads
    /// as nonsense and gets disbelieved.
    #[test]
    fn a_short_stem_says_what_it_turns_round() {
        use crate::primer::TmConditions;
        let p = b"CCCATGAAGACGGTACGC";
        let c = concerns(p, TmConditions::default());
        let h = c.hairpin.as_ref().expect("this one folds hot");
        assert!(h.pairs.len() <= 3, "the stem really is short: {:?}", h.pairs);
        assert!(h.loop_len() >= 3, "and it turns through a real loop");
        let line = &c.lines(p.len())[0];
        assert!(
            line.text.contains(&format!("{} base loop", h.loop_len())),
            "the loop is not in the sentence: {}",
            line.text
        );
    }

    /// The worst thing comes first, because the first line is the one that
    /// gets read. A primer with both a cold fold and a 3′ dimer must lead
    /// with the dimer.
    #[test]
    fn the_worst_concern_is_stated_first() {
        let three_prime = Dimer {
            pairs: vec![(0, 15), (1, 14)],
            dh: -10.0,
            ds: -20.0,
            dg37: -4.0,
            tm: 50.0,
            extends: true,
        };
        let away = Hairpin {
            pairs: vec![(2, 9), (3, 8)],
            dh: -10.0,
            ds: -20.0,
            dg37: -4.0,
            tm: 50.0,
        };
        let c = Concerns { hairpin: Some(away), dimer: Some(three_prime) };
        let lines = c.lines(16);
        assert_eq!(lines.len(), 2);
        assert!(lines[0].text.contains("Two copies") && lines[0].serious, "{:?}", lines);
        assert!(lines[1].text.contains("Folds back") && !lines[1].serious, "{:?}", lines);

        // And the other way round: a fold over the 3′ end outranks a dimer
        // that only ties up primer.
        let over = Hairpin {
            pairs: vec![(8, 15), (9, 14)],
            dh: -10.0,
            ds: -20.0,
            dg37: -4.0,
            tm: 50.0,
        };
        let idle = Dimer {
            pairs: vec![(4, 9), (5, 8)],
            dh: -10.0,
            ds: -20.0,
            dg37: -4.0,
            tm: 50.0,
            extends: false,
        };
        let c = Concerns { hairpin: Some(over), dimer: Some(idle) };
        let lines = c.lines(16);
        assert!(lines[0].text.contains("Folds back") && lines[0].serious, "{:?}", lines);
    }
}
