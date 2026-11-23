//! What will this PCR actually produce?
//!
//! Two primers and a template is the most ordinary thing anybody does with a
//! plasmid, and the two questions that follow it are always the same: *what
//! size band should I see*, and — on the day it goes wrong — *why did I get
//! two bands, or none*. Ori could already design a pair for a region
//! ([`crate::primer::design_pcr`]) and say whether a primer folds or dimerises
//! ([`crate::fold`]). Neither of those answers the question above, because
//! both of them are about the primers and this one is about the **template**:
//! a primer binds where the template lets it, not where it was designed to.
//!
//! So this takes the primers somebody already has — typed in, or the ones
//! saved in the file — finds every place each of them anneals on either
//! strand, and reports every product the set would make. One product is the
//! answer somebody wanted. Two is the answer they needed.
//!
//! What it refuses to do:
//!
//! - **Call a product likely on a ten-base match alone.** A site is only a
//!   site if the stretch that is really annealed still holds at the
//!   temperature the reaction anneals at — which is why [`amplify`] is told
//!   that temperature rather than carrying a threshold of its own. See
//!   [`MARGIN_C`]: the two populations overlap, so no constant could have
//!   done it. A wrong extra band is as bad as a missing one, because it
//!   sends somebody back to redesign a pair that was fine.
//! - **Judge the primers.** Whether a primer folds over its own 3′ end, or
//!   pairs with its partner, is [`crate::fold`]'s question and the Primers
//!   tab already asks it. A template with perfect sites still gives an empty
//!   lane if the two primers prefer each other, and the two halves of that
//!   answer are deliberately computed by different modules.
//! - **Promise the band you will see.** PCR yield depends on the enzyme, the
//!   anneal, the cycle count and the template amount, none of which Ori
//!   knows. What it can say is which products *can* form and which of them
//!   out-competes the others, which is [`Pcr::favoured`].
//! - **Pretend a long product is a product.** Past [`MAX_PRODUCT`] nothing
//!   routine amplifies, so a pairing that far apart is reported as the
//!   distance it is rather than as a band — which is the real answer when
//!   somebody has aimed two primers the wrong way round a circle.

use crate::dna;
use crate::plasmid::{Plasmid, Strand};
use crate::primer::{self, AnnealedSite, TmConditions, MIN_ANNEAL};

/// How far a routine PCR reaches, in bases.
///
/// Not a property of DNA — a property of an afternoon. A standard Taq
/// reaction with a 30-second extension gives up somewhere under a kilobase
/// per step and 10 kb is beyond what anybody expects to see without a long-
/// range enzyme and a changed programme. Pairings further apart than this are
/// still *found*, and reported as a distance, because "those two primers are
/// 11.3 kb apart the way you have aimed them" is the answer.
pub const MAX_PRODUCT: usize = 10_000;

/// How far under its melting temperature a primer is still annealed, °C.
///
/// Both the rule everybody sets an annealing temperature by — a few degrees
/// under the primer's Tm — and the window in which a site is marginal rather
/// than dead.
///
/// **There is no fixed temperature that separates a real site from a
/// spurious one, and looking for one was the first mistake here.** Measured
/// over pBR322 (`probe` in the history of this file), exact stretches of ten
/// bases reach 49 °C when they are GC-rich, while twenty-base stretches drop
/// to 37 °C when they are not — and the M13 reverse primer, which half the
/// plasmids in the world are checked with, has only 46 °C of annealed
/// stretch on pUC19. A constant that admits M13 admits GC-rich 10-mers; one
/// that excludes the 10-mers calls M13 cold. The two populations overlap, so
/// no threshold on the site alone can be right.
///
/// What decides it is not a property of the site: it is the **annealing
/// temperature the reaction is run at**, which is the user's to set and
/// Ori's to be told. A 10-mer holding at 49 °C really does prime on a
/// programme that anneals at 45, and really does not on one that anneals at
/// 60. So [`amplify`] takes the temperature, [`usual_anneal`] guesses the
/// one a person would have set, and the answer is given *at* it.
pub const MARGIN_C: f64 = 5.0;

/// The annealing temperature a person would set for these primers: a few
/// degrees under the coolest of them.
///
/// Deliberately the *whole* primer's Tm, not the part that anneals: this is
/// the number somebody reads off the order sheet when they write the
/// programme, which is the number the reaction is actually run at. Its
/// consequence is worth stating — the primers you ordered always prime at
/// the temperature this returns, by construction — so every extra band
/// Ori reports is a band from a site you did not design, never your own
/// pair being second-guessed.
pub fn usual_anneal(primers: &[Vec<u8>], cond: TmConditions) -> f64 {
    primers
        .iter()
        .filter_map(|p| primer::tm(&dna::clean(p), cond))
        .fold(f64::INFINITY, f64::min)
        - MARGIN_C
}

/// An annealed stretch shorter than this is reported with its length, since
/// a site that short is probably not the one the primer was designed for.
///
/// Above it the stretch is left unsaid: a cloning primer carrying a
/// restriction site or a Gibson arm has a tail *by design*, and reciting
/// "22 bases annealed" about a 22-base footprint reads as a complaint about
/// something the user did on purpose.
const SHORT_ANNEAL: usize = 18;

/// One place one primer anneals.
#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    /// Which primer, as an index into the list handed to [`amplify`].
    pub primer: usize,
    /// Where the part of it that is really on the template sits.
    pub site: AnnealedSite,
    /// How many bases of the primer are annealed here.
    pub annealed: usize,
    /// Melting temperature of the annealed stretch alone — not of the
    /// primer. The number that decides whether this site primes at a given
    /// annealing temperature; see [`MARGIN_C`].
    pub tm: f64,
}

impl Hit {
    /// Is the whole primer down, tail and all?
    pub fn whole(&self) -> bool {
        self.site.tail == 0
    }

    /// Would this site prime at `anneal` °C?
    pub fn primes_at(&self, anneal: f64) -> bool {
        self.tm >= anneal
    }
}

/// A product the pair would make.
#[derive(Debug, Clone, PartialEq)]
pub struct Product {
    /// The site the polymerase starts from, reading forwards.
    pub from: Hit,
    /// The site facing back at it.
    pub to: Hit,
    /// The stretch of template copied, half-open on the top strand; wraps
    /// through the origin on a circular molecule, like a feature.
    pub start: usize,
    pub end: usize,
    /// The product itself, including any 5′ tail either primer carries —
    /// which is the point of a tailed primer, and the reason the length
    /// below is not the distance on the map.
    pub seq: Vec<u8>,
}

impl Product {
    /// The size of the band, in bases.
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    /// How much of it comes off the template, the rest being tails.
    pub fn from_template(&self) -> usize {
        self.len() - self.from.site.tail - self.to.site.tail
    }

    /// The end that holds least well — the one that decides whether this
    /// product forms at all.
    pub fn weaker(&self) -> f64 {
        self.from.tm.min(self.to.tm)
    }

    /// Do both ends sit down well enough to prime at `anneal` °C?
    pub fn primes_at(&self, anneal: f64) -> bool {
        self.weaker() >= anneal
    }

    /// Is this the product of one primer with itself, at two sites? Worth
    /// saying out loud: it is the one someone never designed and so never
    /// looks for.
    pub fn one_primer(&self) -> bool {
        self.from.primer == self.to.primer
    }
}

/// Why no product forms, when none does.
#[derive(Debug, Clone, PartialEq)]
pub enum Nothing {
    /// A primer that anneals nowhere on this template. Named, because it is
    /// usually the wrong file open rather than the wrong primer.
    NoSite(usize),
    /// Both bind, but every pairing is further apart than [`MAX_PRODUCT`].
    /// Carries the shortest of them, which on a circle is the giveaway: aim
    /// them the other way round and the number is the plasmid minus this one.
    TooFar(usize),
    /// Both bind, and on a linear molecule they point away from each other,
    /// so there is nothing between them to copy. Cannot happen on a circle,
    /// where every pair of opposed primers faces each other one way round.
    FacingAway,
    /// Sites exist and pair, but none of them holds at the temperature
    /// asked about. Carries the warmest pairing's weaker end, which is the
    /// anneal that would make a band appear — the actionable form of the
    /// answer, since it is a number somebody can type into a thermocycler.
    TooWeak(f64),
}

/// Every product a set of primers would make on a template, and the reason
/// if there are none.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Pcr {
    /// The products whose both ends prime at [`Pcr::anneal`], shortest
    /// first — see [`Pcr::favoured`] for why that order.
    pub products: Vec<Product>,
    /// Products within [`MARGIN_C`] below it: the ones a touchdown or
    /// gradient programme pulls up, and the ones somebody staring at an
    /// unexpected band is trying to account for. Kept apart from the answer
    /// and never counted in the headline.
    pub faint: Vec<Product>,
    /// Every site found, for drawing on the map.
    pub hits: Vec<Hit>,
    /// Why there is nothing, when [`Pcr::products`] is empty.
    pub why: Option<Nothing>,
    /// The annealing temperature this answer is for. Every verdict here is
    /// conditional on it, so it travels with them rather than being left
    /// for the caller to remember.
    pub anneal: f64,
}

impl Pcr {
    /// The product that wins the reaction: the shortest one.
    ///
    /// Not a guess at yield — a consequence of how PCR works. Every cycle
    /// copies the short product in the time the long one needs part of a
    /// pass, so after thirty cycles a shorter competing product does not
    /// merely appear on the gel, it takes the lane. That is why the list is
    /// shortest-first, and why a second band being *smaller* than the
    /// intended one is worse news than a larger one.
    pub fn favoured(&self) -> Option<&Product> {
        self.products.first()
    }

    /// The band sizes, in the order the list is in.
    pub fn bands(&self) -> Vec<usize> {
        self.products.iter().map(Product::len).collect()
    }

    /// Is the answer the single clean one somebody hoped for?
    pub fn single(&self) -> bool {
        self.products.len() == 1
    }

    /// Any primer that makes more than one of the products, and where it
    /// anneals to do it.
    ///
    /// The fact the product list cannot carry: when one primer anneals
    /// twice, every product line names the same pair of primers and the
    /// thing to change is one of them.
    pub fn doubles(&self) -> Vec<(usize, Vec<(usize, Strand)>)> {
        let mut out: Vec<(usize, Vec<(usize, Strand)>)> = Vec::new();
        for i in 0..self.hits.len() {
            let who = self.hits[i].primer;
            if out.iter().any(|(j, _)| *j == who) {
                continue;
            }
            let mut places: Vec<(usize, Strand)> = self
                .products
                .iter()
                .flat_map(|p| [&p.from, &p.to])
                .filter(|h| h.primer == who)
                .map(|h| (h.site.start, h.site.strand))
                .collect();
            places.sort_by_key(|&(at, s)| (at, s == Strand::Reverse));
            places.dedup();
            if places.len() > 1 {
                out.push((who, places));
            }
        }
        out.sort_by_key(|(i, _)| *i);
        out
    }

    /// The verdict, in one sentence, followed by what it rests on.
    ///
    /// `names` are the primers' names in the same order they were handed to
    /// [`amplify`]; a missing one is referred to by position.
    pub fn lines(&self, names: &[String]) -> Vec<String> {
        let name = |i: usize| -> String {
            names
                .get(i)
                .filter(|s| !s.is_empty())
                .cloned()
                .unwrap_or_else(|| format!("primer {}", i + 1))
        };
        let mut out = Vec::new();
        match (&self.products[..], &self.why) {
            ([], Some(Nothing::NoSite(i))) => out.push(format!(
                "No product: {} does not anneal anywhere on this molecule.",
                name(*i)
            )),
            ([], Some(Nothing::TooFar(d))) => out.push(format!(
                "No product: the primers face each other, but {} apart — past the {} a \
                 routine PCR reaches.",
                size(*d),
                size(MAX_PRODUCT)
            )),
            ([], Some(Nothing::FacingAway)) => out.push(
                "No product: both primers anneal, but they point away from each other, so \
                 there is nothing between them to copy."
                    .into(),
            ),
            ([], Some(Nothing::TooWeak(tm))) => out.push(format!(
                "No product at {:.0} °C: the best pairing has an end that has melted by \
                 then — it holds to {:.0} °C. Annealing at {:.0} °C or below would give it.",
                self.anneal, tm, tm
            )),
            ([], None) => out.push("No product: nothing to amplify.".into()),
            ([p], _) => {
                out.push(format!("One product at {:.0} °C, {}.", self.anneal, size(p.len())));
                out.push(describe(p, &name));
            }
            (many, _) => {
                let sizes: Vec<String> = many.iter().map(|p| size(p.len())).collect();
                out.push(format!(
                    "{} products at {:.0} °C — {}. The gel will show more than one band.",
                    count(many.len()),
                    self.anneal,
                    join(&sizes)
                ));
                out.push(format!(
                    "The {} one out-competes the rest: every cycle copies it in the time \
                     the longer ones need part of a pass.",
                    if many.len() == 2 { "shorter" } else { "shortest" }
                ));
                // Which primer is the culprit, which the product lines do not
                // say: with one primer annealing twice both lines name the
                // same pair, and the thing to fix is the primer, not the pair.
                for (i, places) in self.doubles() {
                    out.push(format!(
                        "{} anneals at {} places: {}.",
                        name(i),
                        places.len(),
                        join(&places.iter().map(|&(at, s)| format!(
                            "{} {}",
                            at + 1,
                            if s == Strand::Reverse { "reverse" } else { "forward" }
                        ))
                        .collect::<Vec<_>>())
                    ));
                }
                out.extend(many.iter().map(|p| describe(p, &name)));
            }
        }
        for p in &self.faint {
            out.push(format!(
                "Below {:.0} °C there is also {}, from {} — one of its ends holds only to \
                 {:.0} °C. A touchdown or gradient programme reaches it.",
                self.anneal,
                size(p.len()),
                name(p.from.primer),
                p.weaker()
            ));
        }
        out
    }
}

/// One line about one product: where it comes from and what makes it.
fn describe(p: &Product, name: &dyn Fn(usize) -> String) -> String {
    // A product that starts and ends at the same base has gone right round:
    // "1001 to 1000" is arithmetically true and reads as a mistake, and this
    // is the ordinary shape of a site-directed mutagenesis, so it gets its
    // own sentence.
    let where_ = if p.start == p.end {
        format!("Right round the molecule from {}", p.start + 1)
    } else if p.end <= p.start {
        format!("{} to {}, through the origin", p.start + 1, p.end)
    } else {
        format!("{} to {}", p.start + 1, p.end)
    };
    let mut s = if p.one_primer() {
        format!(
            "{where_} — both ends are {}, annealing at two places on opposite strands",
            name(p.from.primer)
        )
    } else {
        format!(
            "{where_} — {} forwards, {} back",
            name(p.from.primer),
            name(p.to.primer)
        )
    };
    let tails = p.from.site.tail + p.to.site.tail;
    if tails > 0 {
        s.push_str(&format!(
            ". {} of the {} are primer tail, not template",
            tails,
            size(p.len())
        ));
    }
    // Only when a primer is *partly* down and the part is short: a 17-mer
    // sitting down whole does not need its length reciting back, and a
    // designed tail is not news either. See SHORT_ANNEAL.
    if [&p.from, &p.to].iter().any(|h| !h.whole() && h.annealed < SHORT_ANNEAL) {
        s.push_str(&format!(
            " ({} and {} bases of primer annealed)",
            p.from.annealed, p.to.annealed
        ));
    }
    s.push('.');
    s
}

fn size(n: usize) -> String {
    if n >= 1000 {
        format!("{:.1} kb", n as f64 / 1000.0)
    } else {
        format!("{n} bp")
    }
}

fn count(n: usize) -> &'static str {
    match n {
        2 => "Two",
        3 => "Three",
        4 => "Four",
        5 => "Five",
        _ => "Several",
    }
}

fn join(parts: &[String]) -> String {
    match parts {
        [] => String::new(),
        [a] => a.clone(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
    }
}

/// Distance from `a` round to `b` on a molecule of `n` bases, never zero:
/// a product that starts and ends at the same base is the whole circle.
fn round(n: usize, a: usize, b: usize) -> usize {
    let d = (b + n - a % n) % n;
    if d == 0 {
        n
    } else {
        d
    }
}

/// Every place every primer anneals, weighed.
pub fn sites(p: &Plasmid, primers: &[Vec<u8>], cond: TmConditions) -> Vec<Hit> {
    let n = p.len();
    let mut out = Vec::new();
    for (i, raw) in primers.iter().enumerate() {
        let seq = dna::clean(raw);
        if seq.is_empty() {
            continue;
        }
        for site in primer::find_annealed_sites(p, &seq, MIN_ANNEAL) {
            let annealed = seq.len() - site.tail;
            // The annealed stretch is the primer's 3' end: `annealed` bases
            // of it, whichever strand it sits on.
            let stretch = &seq[site.tail..];
            let Some(tm) = primer::tm(stretch, cond) else { continue };
            debug_assert_eq!(annealed, round(n, site.start, site.end).min(seq.len()));
            out.push(Hit { primer: i, site, annealed, tm });
        }
    }
    out
}

/// What this set of primers makes on this template.
///
/// Order matters only for the names in [`Pcr::lines`]: every primer is tried
/// in both directions and against itself, because the template decides which
/// way round a primer works, not the order it was typed in.
/// `anneal` is the temperature the reaction anneals at, in °C. Pass
/// [`usual_anneal`] for the one a person would have set; pass something
/// lower to ask the other question — *what else could have made this band*.
pub fn amplify(p: &Plasmid, primers: &[Vec<u8>], cond: TmConditions, anneal: f64) -> Pcr {
    let n = p.len();
    let hits = sites(p, primers, cond);
    let mut products: Vec<Product> = Vec::new();
    let mut faint: Vec<Product> = Vec::new();
    let mut nearest_too_far: Option<usize> = None;
    let mut warmest_weak: Option<f64> = None;

    for f in hits.iter().filter(|h| h.site.strand == Strand::Forward) {
        for r in hits.iter().filter(|h| h.site.strand == Strand::Reverse) {
            // The span runs from the forward site's 5' end round to the
            // reverse site's, which on a circle is always one of the two
            // arcs and on a line only exists one way round.
            let span = round(n, f.site.start, r.site.end);
            if !p.circular && (f.site.start + span != r.site.end) {
                continue;
            }
            // Both footprints have to fit inside what is copied. Overlapping
            // primers are real — back-to-back mutagenesis pairs overlap by
            // design — but a site swallowed whole by the other one is not a
            // product, it is two primers annealed to the same stretch.
            let (fl, rl) = (f.annealed, r.annealed);
            if fl > span || rl > span {
                continue;
            }
            if span + f.site.tail + r.site.tail > MAX_PRODUCT {
                nearest_too_far = Some(nearest_too_far.unwrap_or(usize::MAX).min(span));
                continue;
            }
            let fwd = dna::clean(&primers[f.primer]);
            let rev = dna::clean(&primers[r.primer]);
            // The product is the forward primer whole (tail included), the
            // template between the two footprints, then the reverse primer
            // whole, read back along the top strand.
            let mut seq = fwd.clone();
            seq.extend(p.subseq(f.site.end % n, r.site.start));
            seq.extend(dna::revcomp(&rev));
            let product = Product {
                from: f.clone(),
                to: r.clone(),
                start: f.site.start,
                end: r.site.end,
                seq,
            };
            let weaker = product.weaker();
            warmest_weak = Some(warmest_weak.unwrap_or(f64::MIN).max(weaker));
            if product.primes_at(anneal) {
                products.push(product);
            } else if weaker >= anneal - MARGIN_C {
                faint.push(product);
            }
            // Colder than that it is not a product of this reaction, and
            // nothing is invented to say so: `Nothing::TooWeak` carries the
            // warmest pairing's temperature, so the answer is the anneal
            // that would show it rather than a band that is not there.
        }
    }

    // The same product can be reached twice — two primers with the same 3'
    // end, or a palindromic site. Keep the one with most primer down.
    for list in [&mut products, &mut faint] {
        list.sort_by(|a, b| {
            a.len()
                .cmp(&b.len())
                .then(b.from.annealed.cmp(&a.from.annealed))
                .then(b.to.annealed.cmp(&a.to.annealed))
        });
        list.dedup_by(|a, b| a.start == b.start && a.end == b.end && a.len() == b.len());
    }

    let why = if !products.is_empty() {
        None
    } else if let Some(i) = (0..primers.len())
        .filter(|&i| !dna::clean(&primers[i]).is_empty())
        .find(|&i| !hits.iter().any(|h| h.primer == i))
    {
        Some(Nothing::NoSite(i))
    } else if let Some(tm) = warmest_weak {
        // Something faces something, in reach, and is too cold — whether it
        // ended up in `faint` or was dropped as colder still. The warmest
        // pairing's temperature is the answer either way.
        Some(Nothing::TooWeak(tm))
    } else if let Some(d) = nearest_too_far {
        Some(Nothing::TooFar(d))
    } else if hits.is_empty() {
        None
    } else {
        // Sites on both strands, nothing facing anything: only a linear
        // molecule can be in this state.
        Some(Nothing::FacingAway)
    };

    Pcr { products, faint, hits, why, anneal }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::Plasmid;

    fn load(name: &str) -> Plasmid {
        let path = format!("{}/../samples/{name}", env!("CARGO_MANIFEST_DIR"));
        let data = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
        Plasmid::parse(&data, name).unwrap()
    }

    fn cond() -> TmConditions {
        TmConditions::default()
    }

    /// Every test that does not say otherwise asks the question the way the
    /// app does: at the temperature somebody would have set for these very
    /// primers. That makes one invariant hold throughout — the pair you
    /// ordered primes — so anything else a test sees is a site nobody
    /// designed, which is the only kind of surprise worth reporting.
    fn run(p: &Plasmid, primers: &[Vec<u8>]) -> Pcr {
        let anneal = usual_anneal(primers, cond());
        let out = amplify(p, primers, cond(), anneal);
        assert_eq!(out.anneal, anneal);
        out
    }

    /// A primer pair Ori designed for a region must give exactly that region
    /// back as one product — the round trip between the two halves of the
    /// tool, which is the one thing a user is entitled to assume.
    #[test]
    fn a_designed_pair_makes_exactly_the_region_it_was_designed_for() {
        let p = load("pBR322.gb");
        let (start, end) = (1000, 2200);
        let d = primer::design_pcr(&p, start, end, 60.0, cond()).expect("design");
        let out = run(&p, &[d.forward.seq.clone(), d.reverse.seq.clone()]);
        assert!(out.single(), "{:?}", out.lines(&[]));
        let got = out.favoured().unwrap();
        assert_eq!(got.len(), end - start);
        assert_eq!(got.seq, p.subseq(start, end));
        assert_eq!((got.start, got.end), (start, end));
        assert!(got.from.whole() && got.to.whole());
        assert_eq!(got.from_template(), got.len());
    }

    /// The M13 pair on pUC19, which is the thing everybody's first PCR is.
    /// The product must contain the whole lacZα multiple cloning site, and
    /// the numbers must be the ones a catalogue quotes.
    #[test]
    fn the_m13_pair_amplifies_the_cloning_site_of_puc19() {
        let p = load("pUC19.gb");
        let fwd = b"GTAAAACGACGGCCAGT".to_vec(); // M13 -47 / forward
        let rev = b"CAGGAAACAGCTATGAC".to_vec(); // M13 -48 / reverse
        let out = run(&p, &[fwd, rev]);
        assert!(out.single(), "{:?}", out.lines(&[]));
        let band = out.favoured().unwrap();
        // 378..481 on this record: both 17-mers sit down exactly, with the
        // empty polylinker between them. An empty pUC19 is the small band —
        // the one that grows by whatever gets cloned into the MCS, which is
        // the whole reason the reaction is run.
        assert_eq!((band.start, band.end), (378, 481));
        assert_eq!(band.len(), 103);
        // And it really is the cloning site: EcoRI through HindIII.
        let seq = String::from_utf8(band.seq.clone()).unwrap();
        for site in ["GAATTC", "GGTACC", "AAGCTT"] {
            assert!(seq.contains(site), "{site} missing from the M13 product");
        }
    }

    /// Round the origin. A pair aimed across base 1 of a circular plasmid is
    /// an ordinary thing to want, and the only way to get it wrong is to
    /// treat the sequence as a line.
    #[test]
    fn a_product_through_the_origin_is_a_product() {
        let p = load("pBR322.gb");
        let n = p.len();
        let fwd = p.subseq(n - 420, n - 400);
        let rev = dna::revcomp(&p.subseq(180, 200));
        let out = run(&p, &[fwd, rev]);
        assert!(out.single(), "{:?}", out.lines(&[]));
        let band = out.favoured().unwrap();
        assert_eq!(band.len(), 420 + 200);
        assert_eq!(band.start, n - 420);
        assert_eq!(band.end, 200);
        assert_eq!(band.seq, p.subseq(n - 420, 200));
    }

    /// The question the module exists for. A forward primer that anneals at
    /// a second place gives a second band, and the shorter product is the
    /// one that takes the lane.
    #[test]
    fn a_second_site_is_a_second_band_and_the_short_one_wins() {
        let p = load("pBR322.gb");
        // One reverse primer, and a forward one planted twice: once 2 kb
        // away and once 600 bases away.
        let far = p.subseq(1000, 1022);
        let mut seq = p.seq.clone();
        let near = 1000 + 1400;
        seq[near..near + 22].copy_from_slice(&far);
        let p2 = Plasmid { seq, ..p.clone() };
        let rev = dna::revcomp(&p2.subseq(3000, 3022));
        let out = run(&p2, &[far, rev]);
        assert_eq!(out.products.len(), 2, "{:?}", out.lines(&[]));
        assert_eq!(out.bands(), vec![3022 - near, 3022 - 1000]);
        assert_eq!(out.favoured().unwrap().len(), 3022 - near);
        let text = out.lines(&["lacF".into(), "lacR".into()]).join(" ");
        assert!(text.contains("Two products"), "{text}");
        assert!(text.contains("more than one band"), "{text}");
        assert!(text.contains("shorter one out-competes"), "{text}");
        assert!(text.contains("lacF forwards, lacR back"), "{text}");
        assert!(!p2.circular || out.why.is_none());
    }

    /// One primer, two sites on opposite strands, no second primer at all.
    /// Nobody designs this and it is a real band, so it has to be found and
    /// it has to be *said* — hence [`Product::one_primer`].
    #[test]
    fn one_primer_can_amplify_on_its_own() {
        let p = load("pBR322.gb");
        let probe = p.subseq(1500, 1522);
        let mut seq = p.seq.clone();
        let rc = dna::revcomp(&probe);
        seq[2100..2122].copy_from_slice(&rc);
        let p2 = Plasmid { seq, ..p.clone() };
        let out = run(&p2, std::slice::from_ref(&probe));
        assert_eq!(out.products.len(), 1, "{:?}", out.lines(&[]));
        let band = out.favoured().unwrap();
        assert!(band.one_primer());
        assert_eq!(band.len(), 2122 - 1500);
        let text = out.lines(&["probe".into()]).join(" ");
        assert!(text.contains("both ends are probe"), "{text}");
        assert!(text.contains("opposite strands"), "{text}");
    }

    /// A tailed primer's tail is in the product, which is what makes the
    /// product longer than the distance on the map.
    #[test]
    fn a_tail_lengthens_the_product_without_moving_the_site() {
        let p = load("pBR322.gb");
        let mut fwd = b"GCGCGAATTCGCGC".to_vec(); // an EcoRI arm
        let tail = fwd.len();
        fwd.extend(p.subseq(600, 622));
        let rev = dna::revcomp(&p.subseq(1200, 1222));
        let out = run(&p, &[fwd, rev]);
        assert!(out.single(), "{:?}", out.lines(&[]));
        let band = out.favoured().unwrap();
        assert_eq!(band.start, 600);
        assert_eq!(band.end, 1222);
        assert_eq!(band.from_template(), 1222 - 600);
        assert_eq!(band.len(), 1222 - 600 + tail);
        assert!(band.seq.starts_with(b"GCGCGAATTC"));
        assert_eq!(band.from.site.tail, tail);
        let text = out.lines(&[]).join(" ");
        assert!(text.contains("are primer tail, not template"), "{text}");
    }

    /// Build a circular molecule bigger than a routine PCR can cross, so
    /// that distance is a real answer. Deterministic filler, and no repeat
    /// of the template in it — a repeat would plant extra sites and the
    /// test would be measuring the wrong thing.
    fn big() -> Plasmid {
        let p = load("pBR322.gb");
        let mut seq = p.seq.clone();
        let mut x: u64 = 0x5eed;
        while seq.len() < 12_000 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seq.push(b"ACGT"[(x >> 33) as usize % 4]);
        }
        Plasmid { seq, ..p }
    }

    /// Aimed the wrong way round a circle. Both primers bind, there is an
    /// arc between them, and it is most of a 12 kb plasmid — so the answer
    /// is the distance, which is also the hint: turn one of them round.
    #[test]
    fn the_wrong_way_round_a_circle_is_a_distance_not_a_band() {
        let p = big();
        let n = p.len();
        // Forward at 1000 pointing up, reverse at 600 facing back: the only
        // arc runs from 1000 the long way round through the origin to 600.
        let fwd = p.subseq(1000, 1022);
        let rev = dna::revcomp(&p.subseq(600, 622));
        let out = run(&p, &[fwd, rev]);
        assert!(out.products.is_empty(), "{:?}", out.lines(&[]));
        assert_eq!(out.why, Some(Nothing::TooFar(n - 1000 + 622)));
        let text = out.lines(&[]).join(" ");
        assert!(text.contains("No product"), "{text}");
        assert!(text.contains("face each other"), "{text}");
        assert!(text.contains("11.6 kb"), "{text}");
        // And the same two primers the other way round *are* a band, which
        // is the fix the number points at.
        let other = run(&p, &[p.subseq(600, 622), dna::revcomp(&p.subseq(1000, 1022))]);
        assert!(other.single(), "{:?}", other.lines(&[]));
        assert_eq!(other.favoured().unwrap().len(), 1022 - 600);
    }

    /// Facing away is a failure only a *linear* molecule can have: on a
    /// circle the same two primers reach each other the other way round.
    /// Both halves are asserted, because the difference between them is the
    /// whole of what topology means to a PCR.
    #[test]
    fn facing_away_only_happens_on_a_linear_molecule() {
        let p = load("pBR322.gb");
        let mut line = p.clone();
        line.circular = false;
        // Reverse at 500, forward at 3000: back to back, pointing outwards.
        let out = run(&line, &[p.subseq(3000, 3022), dna::revcomp(&p.subseq(500, 522))]);
        assert!(out.products.is_empty());
        assert_eq!(out.why, Some(Nothing::FacingAway));
        assert!(out.lines(&[]).join(" ").contains("point away from each other"));
        // The same primers on the circle amplify everything *outside* them,
        // through the origin — 1.9 kb of pBR322, not nothing.
        let round_it = run(&p, &[p.subseq(3000, 3022), dna::revcomp(&p.subseq(500, 522))]);
        assert!(round_it.single(), "{:?}", round_it.lines(&[]));
        assert_eq!(round_it.favoured().unwrap().len(), p.len() - 3000 + 522);
    }

    /// The wrong file open. The answer has to name which primer is the one
    /// that does not fit, because that is the thing being asked.
    #[test]
    fn a_primer_that_binds_nowhere_is_named() {
        let p = load("pBR322.gb");
        let good = p.subseq(1000, 1022);
        let bad = b"ACGTTTGACCAGGATTACCGATCGATCG".to_vec();
        let out = run(&p, &[good, bad]);
        assert!(out.products.is_empty());
        assert_eq!(out.why, Some(Nothing::NoSite(1)));
        let text = out.lines(&["T7".into(), "junk".into()]).join(" ");
        assert!(text.contains("junk does not anneal"), "{text}");
    }

    /// A ten-base 3′ match is a site by [`MIN_ANNEAL`] and is not a band.
    /// This is the threshold doing its job: the product exists, it is kept
    /// out of the answer, and it is still *there* for the person whose
    /// touchdown programme found it.
    #[test]
    fn a_cold_partial_site_is_not_a_band_but_is_not_hidden_either() {
        let p = load("pBR322.gb");
        // 14 bases of nonsense, then 11 that really are on the template:
        // enough to anneal by MIN_ANNEAL, far too cold to prime.
        let mut fwd = b"TTTTATTTTATTTT".to_vec();
        let real = p.subseq(2000, 2011);
        fwd.extend(&real);
        let rev = dna::revcomp(&p.subseq(2400, 2422));
        let out = run(&p, &[fwd, rev]);
        assert!(out.products.is_empty(), "{:?}", out.lines(&[]));
        assert_eq!(out.faint.len(), 1, "{:?}", out.lines(&[]));
        assert!(matches!(out.why, Some(Nothing::TooWeak(_))));
        let weak = &out.faint[0];
        assert!(weak.from.annealed >= real.len(), "{} annealed", weak.from.annealed);
        assert!(weak.from.tm < out.anneal, "{} °C at {} °C", weak.from.tm, out.anneal);
        let text = out.lines(&[]).join(" ");
        assert!(text.contains(&format!("No product at {:.0} °C", out.anneal)), "{text}");
        assert!(text.contains("touchdown or gradient programme"), "{text}");
    }

    /// Every product reported must really be the bases between its primers,
    /// on the real molecule, whichever way it wraps — checked by rebuilding
    /// it from the plasmid rather than from the walk that found it.
    #[test]
    fn every_product_is_its_own_primers_plus_the_template_between_them() {
        let p = load("pBR322.gb");
        let n = p.len();
        let mut checked = 0;
        for start in [0usize, 700, 2500, n - 300] {
            let end = (start + 900) % n;
            let fwd = p.subseq(start, (start + 22) % n);
            let rev = dna::revcomp(&p.subseq((end + n - 22) % n, end));
            let out = run(&p, &[fwd.clone(), rev.clone()]);
            for band in out.products.iter().chain(&out.faint) {
                assert!(band.seq.starts_with(&dna::clean(&primers_of(band, &fwd, &rev).0)));
                assert_eq!(band.seq, p.subseq(band.start, band.end));
                assert_eq!(band.len(), round(n, band.start, band.end));
                assert_eq!(band.from.site.strand, Strand::Forward);
                assert_eq!(band.to.site.strand, Strand::Reverse);
                checked += 1;
            }
        }
        assert!(checked >= 4, "only {checked} products checked");
    }

    fn primers_of(b: &Product, fwd: &[u8], rev: &[u8]) -> (Vec<u8>, Vec<u8>) {
        (
            if b.from.primer == 0 { fwd.to_vec() } else { rev.to_vec() },
            if b.to.primer == 0 { fwd.to_vec() } else { rev.to_vec() },
        )
    }


    /// **The measurement the whole design rests on**: over 48 designed pairs
    /// on both sample plasmids, does Ori ever report a band that is not
    /// there?
    ///
    /// This is the question a threshold on the site alone could not answer
    /// (see [`MARGIN_C`]), and the reason the annealing temperature is a
    /// parameter. A tool that cries "two bands!" at a clean pair gets turned
    /// off, so the acceptable number of false extra bands here is zero —
    /// and the test asserts the exact count rather than a rate, so that it
    /// fails the first time one appears.
    ///
    /// It also pins the invariant the default temperature exists for: the
    /// pair you designed is always among the products, never merely faint.
    #[test]
    fn a_designed_pair_is_never_reported_as_two_bands() {
        let mut pairs = 0;
        for file in ["pBR322.gb", "pUC19.gb"] {
            let p = load(file);
            let n = p.len();
            for i in 0..24 {
                let start = i * n / 24;
                let end = (start + 400 + i * 37) % n;
                let Some(d) = primer::design_pcr(&p, start, end, 60.0, cond()) else { continue };
                let out = run(&p, &[d.forward.seq.clone(), d.reverse.seq.clone()]);
                let want = p.region_len(start, end);
                assert_eq!(
                    out.bands(),
                    vec![want],
                    "{file} {start}..{end}: {:?}",
                    out.lines(&[])
                );
                assert!(
                    out.faint.is_empty(),
                    "{file} {start}..{end} had faint products: {:?}",
                    out.faint.iter().map(|f| (f.len(), f.weaker())).collect::<Vec<_>>()
                );
                pairs += 1;
            }
        }
        assert_eq!(pairs, 48, "the sweep did not run");
    }

    /// The temperature is the control, and both directions of it are real:
    /// drop the anneal and a marginal site becomes a band, raise it and a
    /// genuine primer stops priming. Without this the parameter could be
    /// ignored and every test above would still pass.
    #[test]
    fn the_annealing_temperature_decides_what_is_a_band() {
        let p = load("pUC19.gb");
        let fwd = b"GTAAAACGACGGCCAGT".to_vec();
        let rev = b"CAGGAAACAGCTATGAC".to_vec();
        let primers = [fwd, rev];
        // M13 reverse has 46 °C of annealed stretch on this record, so the
        // M13 product is a band up to there and nothing above it.
        let warm = amplify(&p, &primers, cond(), 50.0);
        assert!(warm.products.is_empty(), "{:?}", warm.lines(&[]));
        assert_eq!(warm.faint.len(), 1, "{:?}", warm.lines(&[]));
        assert!(matches!(warm.why, Some(Nothing::TooWeak(tm)) if (46.0..47.0).contains(&tm)));
        let text = warm.lines(&[]).join(" ");
        assert!(text.contains("No product at 50 °C"), "{text}");
        assert!(text.contains("or below would give it"), "{text}");

        let cool = amplify(&p, &primers, cond(), 45.0);
        assert_eq!(cool.bands(), vec![103], "{:?}", cool.lines(&[]));
        assert!(cool.lines(&[]).join(" ").contains("One product at 45 °C"));

        // And at 20 °C the answer is *the same*, which is worth asserting
        // because it is the opposite of what one expects: temperature can
        // only promote sites that exist, and these two 17-mers have no other
        // exact ten-base 3′ match anywhere on pUC19. The specificity comes
        // from MIN_ANNEAL, and the temperature decides which of the found
        // sites fire — two different mechanisms doing two different jobs.
        let cold = amplify(&p, &primers, cond(), 20.0);
        assert_eq!(cold.bands(), cool.bands(), "{:?}", cold.lines(&[]));
        assert_eq!(cold.hits.len(), cool.hits.len());
        assert_eq!(cold.hits.len(), 2);
    }

    /// Nothing at all, said plainly rather than crashing.
    #[test]
    fn no_primers_is_not_an_error() {
        let p = load("pBR322.gb");
        let out = run(&p, &[]);
        assert!(out.products.is_empty() && out.hits.is_empty() && out.why.is_none());
        assert_eq!(out.lines(&[]), vec!["No product: nothing to amplify.".to_string()]);
        let blank = run(&p, &[vec![], b"   ".to_vec()]);
        assert!(blank.hits.is_empty() && blank.why.is_none());
    }

    /// Whole-plasmid amplification: a back-to-back pair pointing outwards on
    /// a circle copies the entire molecule, which is how site-directed
    /// mutagenesis is done. The product is the plasmid, not zero bases.
    #[test]
    fn a_back_to_back_pair_copies_the_whole_circle() {
        let p = load("pUC19.gb");
        let n = p.len();
        let fwd = p.subseq(1000, 1022);
        let rev = dna::revcomp(&p.subseq(978, 1000));
        let out = run(&p, &[fwd, rev]);
        assert!(out.single(), "{:?}", out.lines(&[]));
        let band = out.favoured().unwrap();
        assert_eq!(band.len(), n);
        assert_eq!((band.start, band.end), (1000, 1000));
        assert_eq!(band.seq, p.subseq(1000, 1000));
    }
}



#[cfg(test)]
mod reads_as_english {
    //! The sentences themselves, asserted whole.
    //!
    //! Every other test here asks whether the biology is right. This one
    //! asks whether what a user sees is a sentence, because four of them
    //! were not and no assertion about the numbers could have noticed:
    //! "1001 to 1000" for a product that goes right round the molecule,
    //! "(17 and 17 bases of primer annealed)" recited about a primer that is
    //! entirely annealed, a product through the origin that did not say so,
    //! and two bands whose two lines named the same pair of primers while
    //! the fact that mattered — one primer annealing twice — was in neither.

    use super::*;

    fn load(name: &str) -> Plasmid {
        let d = std::fs::read(format!("{}/../samples/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap();
        Plasmid::parse(&d, name).unwrap()
    }

    fn said(p: &Plasmid, primers: &[Vec<u8>], names: &[&str]) -> Vec<String> {
        let c = TmConditions::default();
        let names: Vec<String> = names.iter().map(|s| s.to_string()).collect();
        amplify(p, primers, c, usual_anneal(primers, c)).lines(&names)
    }

    #[test]
    fn the_everyday_answer() {
        let u = load("pUC19.gb");
        let m13 = [b"GTAAAACGACGGCCAGT".to_vec(), b"CAGGAAACAGCTATGAC".to_vec()];
        assert_eq!(
            said(&u, &m13, &["M13 fwd", "M13 rev"]),
            [
                "One product at 41 °C, 103 bp.",
                "379 to 481 — M13 fwd forwards, M13 rev back.",
            ]
        );
    }

    #[test]
    fn a_product_that_wraps_says_so() {
        let p = load("pBR322.gb");
        let primers = [p.subseq(3000, 3022), dna::revcomp(&p.subseq(500, 522))];
        assert_eq!(
            said(&p, &primers, &["ampF", "oriR"]),
            [
                "One product at 51 °C, 1.9 kb.",
                "3001 to 522, through the origin — ampF forwards, oriR back.",
            ]
        );
    }

    #[test]
    fn a_whole_circle_is_not_a_zero_length_product() {
        let u = load("pUC19.gb");
        let primers = [u.subseq(1000, 1022), dna::revcomp(&u.subseq(978, 1000))];
        assert_eq!(
            said(&u, &primers, &["mutF", "mutR"]),
            [
                "One product at 57 °C, 2.7 kb.",
                "Right round the molecule from 1001 — mutF forwards, mutR back.",
            ]
        );
    }

    #[test]
    fn a_tail_is_counted_but_not_complained_about() {
        let p = load("pBR322.gb");
        let primers = [
            [b"GCGCGAATTCGCGC".to_vec(), p.subseq(600, 622)].concat(),
            dna::revcomp(&p.subseq(1200, 1222)),
        ];
        assert_eq!(
            said(&p, &primers, &["tetF-EcoRI", "tetR"]),
            [
                "One product at 57 °C, 636 bp.",
                "601 to 1222 — tetF-EcoRI forwards, tetR back. 14 of the 636 bp are \
                 primer tail, not template.",
            ]
        );
    }

    #[test]
    fn two_bands_name_the_primer_to_change() {
        let p = load("pBR322.gb");
        let far = p.subseq(1000, 1022);
        let mut seq = p.seq.clone();
        seq[2400..2422].copy_from_slice(&far);
        let p2 = Plasmid { seq, ..p.clone() };
        let primers = [far, dna::revcomp(&p2.subseq(3000, 3022))];
        assert_eq!(
            said(&p2, &primers, &["tetF", "tetR"]),
            [
                "Two products at 48 °C — 622 bp and 2.0 kb. The gel will show more \
                 than one band.",
                "The shorter one out-competes the rest: every cycle copies it in the \
                 time the longer ones need part of a pass.",
                "tetF anneals at 2 places: 1001 forward and 2401 forward.",
                "2401 to 3022 — tetF forwards, tetR back.",
                "1001 to 3022 — tetF forwards, tetR back.",
            ]
        );
    }

    #[test]
    fn a_primer_for_the_wrong_plasmid() {
        let p = load("pBR322.gb");
        let primers = [p.subseq(1000, 1022), b"ACGTTTGACCAGGATTACCGATCGATCG".to_vec()];
        assert_eq!(
            said(&p, &primers, &["tetF", "junk"]),
            ["No product: junk does not anneal anywhere on this molecule."]
        );
    }
}
