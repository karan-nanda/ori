//! Gateway cloning: site-specific recombination between `att` sites.
//!
//! Not cutting and joining at all. Lambda integrase swaps two molecules'
//! flanks at a pair of matched `att` sites, so a gene moves between vectors
//! without an enzyme that cuts DNA, without matching restriction sites, and
//! without a ligation. Two reactions, each the other run backwards:
//!
//! - **BP**: `attB` × `attP` → `attL` + `attR`. A PCR product with `attB`
//!   ends plus a donor vector gives an entry clone.
//! - **LR**: `attL` × `attR` → `attB` + `attP`. An entry clone plus a
//!   destination vector gives an expression clone.
//!
//! Sites are numbered, and **a 1 only ever recombines with a 1**. That is the
//! whole of Gateway's directionality: there is no way round for the insert to
//! go in, because the two ends are chemically different reactions.
//!
//! # Where the sequence comes from
//!
//! Nowhere. Ori holds no `att` sequences and no table of them.
//!
//! This is the thing that made Gateway look unbuildable, and the note under
//! `fusion.rs` said as much — an `attP` site is ~200 bases of phage lambda,
//! and a tool that carried a transcribed copy of somebody's vector would be
//! wrong the day a supplier revised it, in a way nobody could see. But the
//! sequences are already in the files: a Gateway vector is distributed as an
//! annotated GenBank file, because the sites are the thing it is sold for. So
//! this module reads them off the annotations, exactly as [`crate::fusion`]
//! reads a fusion off the parts the file already names.
//!
//! **The crossover point is derived too.** Recombination happens in a short
//! core shared by the two partners — which is *why* they are partners — so
//! the core is simply the longest stretch the two annotated sites have in
//! common. Ori finds it by looking, rather than being told. An `att` site
//! revised by its supplier therefore still works, and a mislabelled one fails
//! loudly instead of producing a plausible wrong molecule.
//!
//! # What it refuses to do
//!
//! - **Guess where the sites are.** Only features the file labels `attB1`,
//!   `attL2` and so on are considered. A plasmid that is a Gateway vector but
//!   says so nowhere is not one, as far as Ori is concerned.
//! - **Recombine a 1 with a 2**, or a `B` with an `L`. Those reactions do not
//!   happen, and offering them would be inventing chemistry.
//! - **Decide which molecule to flip.** Whether the two parents read the same
//!   way round is answered by trying it: the orientation that rebuilds a
//!   valid core at *both* junctions is the one the molecules take. If neither
//!   does, that is reported rather than guessed around.

use crate::assembly::clip;
use crate::dna;
use crate::plasmid::{Feature, Plasmid, Strand, region_len};

/// Shortest run shared by two partner sites that is worth calling a core.
///
/// The real overlap is seven bases. This is deliberately no larger: the point
/// is to find the shared stretch, and demanding more would reject a correctly
/// annotated pair whose features were trimmed tight to the core.
pub const MIN_CORE: usize = 7;

/// Which half of Gateway this is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reaction {
    /// `attB` × `attP` → `attL` + `attR`. Makes an entry clone.
    Bp,
    /// `attL` × `attR` → `attB` + `attP`. Makes an expression clone.
    Lr,
}

impl Reaction {
    pub fn name(&self) -> &'static str {
        match self {
            Reaction::Bp => "BP",
            Reaction::Lr => "LR",
        }
    }

    /// What the enzyme mix is sold as.
    pub fn clonase(&self) -> &'static str {
        match self {
            Reaction::Bp => "BP Clonase",
            Reaction::Lr => "LR Clonase",
        }
    }

    /// The site letters this reaction leaves behind: on the molecule that
    /// keeps the insert first, then on the by-product.
    pub fn gives(&self) -> (char, char) {
        match self {
            Reaction::Bp => ('L', 'R'),
            Reaction::Lr => ('B', 'P'),
        }
    }

    /// What the product is called on the bench.
    pub fn product_name(&self) -> &'static str {
        match self {
            Reaction::Bp => "entry clone",
            Reaction::Lr => "expression clone",
        }
    }
}

/// One `att` site, as the file declares it.
#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    /// `B`, `P`, `L` or `R`.
    pub kind: char,
    /// The number after the letter: 1 recombines only with 1.
    pub number: u32,
    pub start: usize,
    pub end: usize,
    pub label: String,
}

impl Site {
    /// The bases of the site itself.
    pub fn seq(&self, p: &Plasmid) -> Vec<u8> {
        p.subseq(self.start, self.end)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct GatewayError(pub String);

impl std::fmt::Display for GatewayError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for GatewayError {}

/// Every `att` site a plasmid's own annotations declare.
///
/// Read from the label rather than the sequence, because the label is what a
/// vector's supplier publishes and the sequence is what they might revise.
/// `attB1`, `ATTL2`, `attR1 (partial)` and `attP2 site` all parse; anything
/// without `att` and a letter and a number does not.
pub fn sites(p: &Plasmid) -> Vec<Site> {
    let mut out: Vec<Site> = p
        .features
        .iter()
        .filter_map(|f| {
            let label = if f.label.is_empty() {
                f.qualifiers.iter().find(|(k, _)| k == "label").map(|(_, v)| v.clone())?
            } else {
                f.label.clone()
            };
            let (kind, number) = parse_att(&label)?;
            Some(Site { kind, number, start: f.start, end: f.end, label })
        })
        .collect();
    out.sort_by_key(|s| (s.number, s.start));
    out
}

/// `attL1` → `('L', 1)`. The letter must be one of the four, so a feature
/// called `attachment` or `atto565` is not mistaken for a site.
fn parse_att(label: &str) -> Option<(char, u32)> {
    let low = label.to_ascii_lowercase();
    let at = low.find("att")?;
    let mut rest = low[at + 3..].chars();
    let kind = rest.next()?.to_ascii_uppercase();
    if !"BPLR".contains(kind) {
        return None;
    }
    let digits: String = rest.take_while(|c| c.is_ascii_digit()).collect();
    if digits.is_empty() {
        return None;
    }
    Some((kind, digits.parse().ok()?))
}

/// Which reaction these two site kinds make, if any.
pub fn reaction_for(a: char, b: char) -> Option<Reaction> {
    match (a, b) {
        ('B', 'P') | ('P', 'B') => Some(Reaction::Bp),
        ('L', 'R') | ('R', 'L') => Some(Reaction::Lr),
        _ => None,
    }
}

/// A finished recombination.
#[derive(Debug, Clone, PartialEq)]
pub struct Gateway {
    pub reaction: Reaction,
    /// The parent whose backbone the insert ended up on, by name.
    pub onto: String,
    /// The molecule worth keeping: the insert on the second parent's backbone.
    pub product: Plasmid,
    /// The other circle the reaction makes, which the selection has to kill.
    pub byproduct: Plasmid,
    /// The shared stretch found at each junction, lowest site number first.
    pub cores: Vec<Vec<u8>>,
    /// Where the insert sits in `product`, `[start, end)`.
    pub insert_at: (usize, usize),
    pub warnings: Vec<String>,
}

impl Gateway {
    /// The answer in a sentence.
    pub fn verdict(&self) -> String {
        format!(
            "{} reaction: {} bp moves onto {}'s backbone, giving a {} bp {} and a {} bp by-product. Recombines at {} cores of {} and {} bases.",
            self.reaction.name(),
            self.insert_at.1 - self.insert_at.0,
            self.onto,
            self.product.len(),
            self.reaction.product_name(),
            self.byproduct.len(),
            self.cores.len(),
            self.cores.first().map(|c| c.len()).unwrap_or(0),
            self.cores.get(1).map(|c| c.len()).unwrap_or(0),
        )
    }
}

/// Recombine `insert_on` (the molecule whose flanked segment you want to
/// keep) with `backbone_from`.
///
/// Both must carry two matched, numbered sites. The orientation of the second
/// molecule is not asked for: both are tried and the one that rebuilds a core
/// at *both* junctions is used.
pub fn recombine(
    insert_on: &Plasmid,
    backbone_from: &Plasmid,
    name: &str,
) -> Result<Gateway, GatewayError> {
    let (a_sites, b_sites) = (sites(insert_on), sites(backbone_from));
    if a_sites.is_empty() {
        return Err(GatewayError(format!(
            "{} has no annotated att sites, so Ori has nothing to recombine — a Gateway vector names them in the file",
            insert_on.name
        )));
    }
    if b_sites.is_empty() {
        return Err(GatewayError(format!(
            "{} has no annotated att sites, so Ori has nothing to recombine — a Gateway vector names them in the file",
            backbone_from.name
        )));
    }

    // Pair the sites by number: a 1 only ever meets a 1.
    let mut pairs: Vec<(Site, Site, Reaction)> = Vec::new();
    for a in &a_sites {
        for b in &b_sites {
            if a.number != b.number {
                continue;
            }
            if let Some(r) = reaction_for(a.kind, b.kind) {
                pairs.push((a.clone(), b.clone(), r));
            }
        }
    }
    pairs.sort_by_key(|(a, _, _)| a.number);
    pairs.dedup_by_key(|(a, _, _)| a.number);

    if pairs.len() < 2 {
        return Err(GatewayError(describe_no_pair(&a_sites, &b_sites, pairs.len())));
    }
    let reaction = pairs[0].2;
    if pairs.iter().any(|(_, _, r)| *r != reaction) {
        return Err(GatewayError(
            "the two site pairs are different reactions — one BP and one LR cannot run together".into(),
        ));
    }
    let (first, second) = (pairs[0].clone(), pairs[1].clone());

    // Which way round the second molecule reads is answered by trying it.
    let forward = attempt(insert_on, backbone_from, &first, &second, reaction, name, false);
    let flipped = attempt(insert_on, backbone_from, &first, &second, reaction, name, true);
    let mut got = match (forward, flipped) {
        (Ok(a), Ok(b)) => {
            // Both rebuild a core: take the one with more core to show for
            // it, which is the real alignment rather
            // than a short coincidence.
            if core_total(&b) > core_total(&a) { b } else { a }
        }
        (Ok(a), Err(_)) => a,
        (Err(_), Ok(b)) => b,
        (Err(e), Err(_)) => return Err(e),
    };

    got.warnings.extend(selection_warnings(&got));
    Ok(got)
}

fn core_total(g: &Gateway) -> usize {
    g.cores.iter().map(|c| c.len()).sum()
}

/// Why there was nothing to run, in the words that say what to do about it.
fn describe_no_pair(a: &[Site], b: &[Site], found: usize) -> String {
    let show = |s: &[Site]| {
        s.iter().map(|x| x.label.clone()).collect::<Vec<_>>().join(", ")
    };
    if found == 1 {
        return format!(
            "only one pair of sites matches ({} against {}), which gives a single fused circle rather than a swap — Gateway needs both numbers",
            show(a),
            show(b)
        );
    }
    format!(
        "no site pair can recombine: {} against {}. A 1 only ever meets a 1, B only meets P, and L only meets R",
        show(a),
        show(b)
    )
}

/// Build the two products for one orientation of the second molecule.
fn attempt(
    a_mol: &Plasmid,
    b_mol: &Plasmid,
    first: &(Site, Site, Reaction),
    second: &(Site, Site, Reaction),
    reaction: Reaction,
    name: &str,
    flip: bool,
) -> Result<Gateway, GatewayError> {
    let b_mol = if flip { &flipped(b_mol) } else { b_mol };
    let b_sites = sites(b_mol);
    let find = |n: u32| b_sites.iter().find(|s| s.number == n).cloned();
    let (Some(b1), Some(b2)) = (find(first.0.number), find(second.0.number)) else {
        return Err(GatewayError("a site vanished when the molecule was turned over".into()));
    };

    // The core: the longest stretch the two partners share. Found, not known.
    let core1 = shared_core(&first.0.seq(a_mol), &b1.seq(b_mol))
        .ok_or_else(|| GatewayError(format!(
            "{} and {} share no stretch of {MIN_CORE} bases, so they are not partners however they are labelled",
            first.0.label, b1.label
        )))?;
    let core2 = shared_core(&second.0.seq(a_mol), &b2.seq(b_mol))
        .ok_or_else(|| GatewayError(format!(
            "{} and {} share no stretch of {MIN_CORE} bases, so they are not partners however they are labelled",
            second.0.label, b2.label
        )))?;

    // Crossover points: where each core sits on each molecule.
    let p1 = crossover(a_mol, &first.0, &core1)?;
    let p2 = crossover(a_mol, &second.0, &core2)?;
    let q1 = crossover(b_mol, &b1, &core1)?;
    let q2 = crossover(b_mol, &b2, &core2)?;

    // The insert runs between the first molecule's two crossovers; the
    // backbone is what is left of the second molecule between its own.
    let insert = a_mol.subseq(p1, p2);
    let keep_a = a_mol.subseq(p2, p1); // the first molecule's own backbone
    let swap_b = b_mol.subseq(q1, q2); // what the second molecule gives up
    let keep_b = b_mol.subseq(q2, q1); // the backbone the insert lands on

    // On a circle `subseq(x, x)` is the whole molecule rather than nothing,
    // so coincident crossovers have to be caught by the coordinates.
    if p1 == p2 || q1 == q2 {
        return Err(GatewayError(
            "the two sites recombine at the same point, so nothing is flanked between them".into(),
        ));
    }

    // How much of each parent's site survives on each side of its
    // crossover. `reach` is measured forward round the molecule, so a site
    // running through the origin is handled like any other.
    let reach = |p: &Plasmid, from: usize, to: usize| (to + p.len() - from) % p.len().max(1);
    let product_spans = [
        (reach(b_mol, b1.start, q1), reach(a_mol, p1, first.0.end)),
        (reach(a_mol, second.0.start, p2), reach(b_mol, q2, b2.end)),
    ];
    let byproduct_spans = [
        (reach(a_mol, first.0.start, p1), reach(b_mol, q1, b1.end)),
        (reach(b_mol, b2.start, q2), reach(a_mol, p2, second.0.end)),
    ];

    let (kept, lost) = reaction.gives();
    let product = assemble(
        name,
        &format!(
            "{} {} of {} into {} ({} bp insert)",
            reaction.name(),
            reaction.product_name(),
            a_mol.name,
            b_mol.name,
            insert.len()
        ),
        (&insert, a_mol, p1),
        (&keep_b, b_mol, q2),
        kept,
        (first.0.number, second.0.number),
        (&[p1, p2], &[q1, q2]),
        &product_spans,
    );
    let insert_at = (0, insert.len());

    let byproduct = assemble(
        &format!("{name}_byproduct"),
        &format!("{} by-product: {} on {}'s backbone", reaction.name(), b_mol.name, a_mol.name),
        (&swap_b, b_mol, q1),
        (&keep_a, a_mol, p2),
        lost,
        (first.0.number, second.0.number),
        (&[q1, q2], &[p1, p2]),
        &byproduct_spans,
    );

    Ok(Gateway {
        reaction,
        onto: b_mol.name.clone(),
        product,
        byproduct,
        cores: vec![core1, core2],
        insert_at,
        warnings: vec![],
    })
}

/// Join two stretches into a circle, carrying each one's annotations and
/// naming the two new junctions for the sites they have become.
#[allow(clippy::too_many_arguments)]
fn assemble(
    name: &str,
    description: &str,
    front: (&[u8], &Plasmid, usize),
    back: (&[u8], &Plasmid, usize),
    kind: char,
    numbers: (u32, u32),
    spent: (&[usize], &[usize]),
    // For each junction, how many bases of the new site lie before the
    // crossover and how many after.
    spans: &[(usize, usize)],
) -> Plasmid {
    let (front_seq, front_from, front_at) = front;
    let (back_seq, back_from, back_at) = back;
    let seq = [front_seq, back_seq].concat();
    let total = seq.len().max(1);

    let mut features = carried(front_from, front_at, front_seq.len(), 0, total, spent.0);
    features.extend(carried(back_from, back_at, back_seq.len(), front_seq.len(), total, spent.1));
    // The junctions themselves, which are what the next reaction will need.
    //
    // Each new site is annotated across **what it is actually made of**: the
    // part of one parent's site lying before the crossover, plus the part of
    // the other's lying after it. Nothing is inferred — both lengths are
    // read off the two parents' own annotations.
    //
    // Two earlier versions were wrong in ways worth keeping written down.
    // A **zero-length** feature is read by Ori as the whole molecule on a
    // circle, so it annotated an entire 3,292 bp entry clone as `attL1`. And
    // annotating just the **core** was accurate but useless: at 14 bp it
    // falls under the 20 bp the feature list hides by default, so the one
    // annotation the user needs — the site that lets them run the next
    // reaction — was invisible on the molecule that was just built for them.
    for ((at, n), (before, after)) in
        [(0usize, numbers.0), (front_seq.len(), numbers.1)].iter().zip(spans)
    {
        let span = (before + after).max(1);
        let start = (at + total - before.min(&total)) % total;
        let end = (start + span) % total;
        features.push(Feature {
            kind: "misc_recomb".into(),
            label: format!("att{kind}{n}"),
            start,
            end,
            strand: Strand::Forward,
            qualifiers: vec![
                ("label".into(), format!("att{kind}{n}")),
                ("note".into(), "recombination junction".into()),
            ],
        });
    }
    Plasmid {
        name: name.to_string(),
        description: description.to_string(),
        seq,
        circular: true,
        features,
    }
}

/// The annotations of `from` that fall in `[at, at + len)`, moved to sit at
/// `offset` in the new molecule and clipped at both ends.
fn carried(
    from: &Plasmid,
    at: usize,
    len: usize,
    offset: usize,
    total: usize,
    spent: &[usize],
) -> Vec<Feature> {
    let n = from.len().max(1);
    from.features
        .iter()
        .filter(|f| !is_spent_site(from, f, spent))
        .filter_map(|f| {
            let rel = (f.start + n - at) % n;
            let flen = region_len(n, from.circular, f.start, f.end);
            let (s, e) = clip(rel as i64, flen, len, n)?;
            Some(Feature { start: offset + s, end: (offset + e) % total, ..f.clone() })
        })
        .collect()
}

/// Was this feature an `att` site that the reaction consumed?
///
/// A site that recombined does not exist any more: it became one half of a
/// new site, which [`assemble`] annotates instead. Carrying the old label
/// across clipped in half would be the quietest kind of wrong — a product
/// labelled `attL1` that no clonase will ever touch again, on a map where it
/// looks entirely normal.
fn is_spent_site(p: &Plasmid, f: &Feature, crossovers: &[usize]) -> bool {
    let label = if f.label.is_empty() {
        match f.qualifiers.iter().find(|(k, _)| k == "label") {
            Some((_, v)) => v.clone(),
            None => return false,
        }
    } else {
        f.label.clone()
    };
    if parse_att(&label).is_none() {
        return false;
    }
    let n = p.len().max(1);
    let len = region_len(n, p.circular, f.start, f.end);
    crossovers.iter().any(|&x| (x + n - f.start) % n < len)
}

/// The longest stretch two sites have in common, which is the core they
/// recombine at. Returned only if it is long enough to mean anything.
pub fn shared_core(a: &[u8], b: &[u8]) -> Option<Vec<u8>> {
    let mut best: &[u8] = &[];
    for i in 0..a.len() {
        // Longest common substring, the plain way. att sites are a couple of
        // hundred bases at most, so this is instant and obvious.
        // ponytail: O(n*m) scan, a suffix automaton if sites ever get long.
        for j in (i + best.len() + 1)..=a.len() {
            let cand = &a[i..j];
            if b.windows(cand.len()).any(|w| w == cand) {
                best = cand;
            } else {
                break;
            }
        }
    }
    (best.len() >= MIN_CORE).then(|| best.to_vec())
}

/// Where a core sits on the molecule carrying `site`, as a cut point: the
/// middle of the core, which is where strand exchange happens.
fn crossover(p: &Plasmid, site: &Site, core: &[u8]) -> Result<usize, GatewayError> {
    let seq = site.seq(p);
    let at = seq
        .windows(core.len())
        .position(|w| w == core)
        .ok_or_else(|| GatewayError(format!("the core is not in {} after all", site.label)))?;
    Ok((site.start + at + core.len() / 2) % p.len().max(1))
}

/// The same molecule read from its other strand, annotations and all.
fn flipped(p: &Plasmid) -> Plasmid {
    let n = p.len();
    Plasmid {
        seq: dna::revcomp(&p.seq),
        features: p
            .features
            .iter()
            .map(|f| {
                let len = region_len(n, p.circular, f.start, f.end);
                let start = (n + n - f.start - len) % n.max(1);
                Feature {
                    start,
                    end: (start + len) % n.max(1),
                    strand: match f.strand {
                        Strand::Forward => Strand::Reverse,
                        Strand::Reverse => Strand::Forward,
                        Strand::None => Strand::None,
                    },
                    ..f.clone()
                }
            })
            .collect(),
        ..p.clone()
    }
}

/// What will be on the plate, which is the half of Gateway that is selection
/// rather than recombination.
///
/// The reaction always makes both circles. What makes the plate clean is that
/// the by-product carries a toxin, so only the product survives — and if that
/// toxin ended up on the product instead, nothing will grow at all.
fn selection_warnings(g: &Gateway) -> Vec<String> {
    let mut out = Vec::new();
    let toxin = |p: &Plasmid| {
        p.features.iter().any(|f| {
            let l = f.label.to_ascii_lowercase();
            l.contains("ccdb") || l.contains("ccd b")
        })
    };
    match (toxin(&g.product), toxin(&g.byproduct)) {
        (true, _) => out.push(
            "the ccdB cassette ended up on the product, not the by-product — nothing will grow, and the sites are probably the wrong way round".into(),
        ),
        (false, false) => out.push(
            "no ccdB is annotated on either circle, so nothing kills the by-product — expect a background of the starting vector unless the selection is something else".into(),
        ),
        (false, true) => {}
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_label_is_read_as_a_site_or_not_at_all() {
        assert_eq!(parse_att("attB1"), Some(('B', 1)));
        assert_eq!(parse_att("ATTL2"), Some(('L', 2)));
        assert_eq!(parse_att("attR1 (partial)"), Some(('R', 1)));
        assert_eq!(parse_att("pDONR attP2 site"), Some(('P', 2)));
        // Not sites, and the near misses matter: a tool that took these
        // would recombine a dye or a promoter.
        assert_eq!(parse_att("attachment"), None);
        assert_eq!(parse_att("atto565"), None);
        assert_eq!(parse_att("attB"), None);
        assert_eq!(parse_att("lacZ"), None);
    }

    #[test]
    fn only_matching_letters_and_numbers_react() {
        assert_eq!(reaction_for('B', 'P'), Some(Reaction::Bp));
        assert_eq!(reaction_for('P', 'B'), Some(Reaction::Bp));
        assert_eq!(reaction_for('L', 'R'), Some(Reaction::Lr));
        // The ones that do not happen.
        assert_eq!(reaction_for('B', 'L'), None);
        assert_eq!(reaction_for('L', 'L'), None);
        assert_eq!(reaction_for('B', 'R'), None);
        assert_eq!(reaction_for('P', 'P'), None);
    }

    #[test]
    fn the_core_is_the_longest_shared_stretch_and_short_ones_do_not_count() {
        let a = b"GGGGGGTTTGTACAAAAAAGCAGGCTCCCCCC";
        let b = b"AAAAAATTTGTACAAAAAAGCAGGCTTTTTTT";
        let core = shared_core(a, b).unwrap();
        assert_eq!(core, b"TTTGTACAAAAAAGCAGGCT".to_vec());
        // Six shared bases is not a core, so there is no answer at all.
        assert!(shared_core(b"AAAAAACGATC", b"TTTTTTCGATC").is_none());
    }

    #[test]
    fn a_short_coincidence_is_not_a_core() {
        assert!(shared_core(b"ACGTAC", b"ACGTAC").is_none(), "six bases is under the floor");
        assert!(shared_core(b"ACGTACG", b"TTACGTACGTT").is_some(), "seven is a core");
    }
}

#[cfg(test)]
mod recombining {
    //! A whole reaction, on molecules built to have the shape real Gateway
    //! vectors have.
    //!
    //! The `att` sites here are **synthetic**: they share a core, which is
    //! the only property the module uses, and their arms are filler. They are
    //! not transcriptions of anybody's vector, and they must not be read as
    //! reference sequence — the point of the module is that Ori holds no
    //! reference sequence at all. What they prove is the arithmetic: that the
    //! right segment moves onto the right backbone, and the toxin with it.

    use super::*;

    /// Deterministic filler with no accidental repeats. A cycled motif would
    /// be a repeat the core-finder could latch onto.
    fn filler(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(seed >> 33) as usize % 4]
            })
            .collect()
    }

    fn feat(kind: &str, label: &str, start: usize, end: usize) -> Feature {
        Feature {
            kind: kind.into(),
            label: label.into(),
            start,
            end,
            strand: Strand::Forward,
            qualifiers: vec![("label".into(), label.into())],
        }
    }

    /// Lay parts end to end, annotating each one.
    fn build(name: &str, parts: &[(&str, &str, Vec<u8>)]) -> Plasmid {
        let mut seq = Vec::new();
        let mut features = Vec::new();
        for (kind, label, bases) in parts {
            let at = seq.len();
            seq.extend_from_slice(bases);
            features.push(feat(kind, label, at, seq.len()));
        }
        Plasmid {
            name: name.into(),
            description: String::new(),
            seq,
            circular: true,
            features,
        }
    }

    struct Pair {
        entry: Plasmid,
        dest: Plasmid,
        gene: Vec<u8>,
    }

    /// An entry clone and a destination vector that share two cores.
    fn pair() -> Pair {
        let core1 = filler(20, 1);
        let core2 = filler(20, 2);
        let gene = filler(600, 3);
        let ccdb = filler(400, 4);

        let att = |arm_a: u64, core: &[u8], arm_b: u64| {
            [filler(25, arm_a), core.to_vec(), filler(25, arm_b)].concat()
        };

        let entry = build(
            "pENTR-gene",
            &[
                ("misc_recomb", "attL1", att(10, &core1, 11)),
                ("CDS", "myGene", gene.clone()),
                ("misc_recomb", "attL2", att(12, &core2, 13)),
                ("CDS", "KanR", filler(800, 14)),
            ],
        );
        let dest = build(
            "pDEST",
            &[
                ("misc_recomb", "attR1", att(20, &core1, 21)),
                ("CDS", "ccdB", ccdb),
                ("misc_recomb", "attR2", att(22, &core2, 23)),
                ("CDS", "AmpR", filler(900, 24)),
            ],
        );
        Pair { entry, dest, gene }
    }

    fn labels(p: &Plasmid) -> Vec<String> {
        p.features.iter().map(|f| f.label.clone()).collect()
    }

    fn has(p: &Plasmid, label: &str) -> bool {
        labels(p).iter().any(|l| l == label)
    }

    /// The whole claim in one test: the gene moves onto the destination's
    /// backbone, and the toxin does not come with it.
    #[test]
    fn the_gene_lands_on_the_destination_backbone_and_the_toxin_does_not() {
        let Pair { entry, dest, gene } = pair();
        let g = recombine(&entry, &dest, "pEXP").unwrap();

        assert_eq!(g.reaction, Reaction::Lr, "attL against attR is an LR reaction");

        // The product: the gene, on the destination's marker, no toxin.
        let seq = String::from_utf8(g.product.seq.clone()).unwrap();
        assert!(seq.contains(&String::from_utf8(gene.clone()).unwrap()), "the gene must be in the product");
        assert!(has(&g.product, "myGene"), "and annotated: {:?}", labels(&g.product));
        assert!(has(&g.product, "AmpR"), "on the destination's backbone");
        assert!(!has(&g.product, "ccdB"), "the toxin must not come along: {:?}", labels(&g.product));
        assert!(!has(&g.product, "KanR"), "nor the entry vector's own marker");
        assert!(g.product.circular);

        // The by-product is the mirror image, and it is what the selection
        // has to kill.
        assert!(has(&g.byproduct, "ccdB"), "{:?}", labels(&g.byproduct));
        assert!(has(&g.byproduct, "KanR"));
        assert!(!has(&g.byproduct, "myGene"));

        // Every base of both parents is accounted for exactly once.
        assert_eq!(
            g.product.len() + g.byproduct.len(),
            entry.len() + dest.len(),
            "recombination moves bases, it does not make or lose them"
        );
    }

    /// The junctions have to be annotated, because the next reaction needs
    /// them: an expression clone's `attB` sites are how it goes anywhere else.
    #[test]
    fn the_new_junctions_are_named_for_what_they_have_become() {
        let Pair { entry, dest, .. } = pair();
        let g = recombine(&entry, &dest, "pEXP").unwrap();
        // LR gives attB on the product and attP on the by-product.
        assert!(has(&g.product, "attB1"), "{:?}", labels(&g.product));
        assert!(has(&g.product, "attB2"));
        assert!(has(&g.byproduct, "attP1"), "{:?}", labels(&g.byproduct));
        assert!(has(&g.byproduct, "attP2"));
        // And the old names are gone from the product: an attL that survived
        // would mean the reaction had not happened there.
        assert!(!has(&g.product, "attL1"));
        assert!(!has(&g.product, "attR1"));
    }

    /// A junction annotated as a point is read as the whole circle.
    ///
    /// Ori takes `start == end` on a circular molecule to mean the whole of
    /// it, which is right for a feature that wraps and catastrophic for a
    /// crossover: the first version annotated `attL1` across all 3,292 bases
    /// of an entry clone. The unit tests all passed — they asked whether the
    /// label was there, not how big it was.
    #[test]
    fn a_junction_is_annotated_across_its_core_not_across_everything() {
        let Pair { entry, dest, .. } = pair();
        let g = recombine(&entry, &dest, "pEXP").unwrap();
        let total = g.product.len();
        for f in g.product.features.iter().filter(|f| f.label.starts_with("attB")) {
            let len = region_len(total, true, f.start, f.end);
            assert_ne!(f.start, f.end, "{} is a point feature, so it reads as the whole circle", f.label);
            assert!(
                len >= MIN_CORE && len < total / 2,
                "{} spans {len} of {total} bases, which is not a core",
                f.label
            );
        }
    }

    /// The reaction runs whichever way round the destination was drawn, and
    /// Ori works that out by trying rather than by being told.
    #[test]
    fn the_destination_may_be_drawn_either_way_round() {
        let Pair { entry, dest, gene } = pair();
        let straight = recombine(&entry, &dest, "pEXP").unwrap();

        let other_way = flipped(&dest);
        let turned = recombine(&entry, &other_way, "pEXP").unwrap();

        let gene_s = String::from_utf8(gene).unwrap();
        for g in [&straight, &turned] {
            let seq = String::from_utf8(g.product.seq.clone()).unwrap();
            let rc = String::from_utf8(dna::revcomp(g.product.seq.as_slice())).unwrap();
            assert!(
                seq.contains(&gene_s) || rc.contains(&gene_s),
                "the gene must be in the product whichever way the vector was drawn"
            );
            assert!(!has(&g.product, "ccdB"), "and the toxin must never come along");
        }
        assert_eq!(straight.product.len(), turned.product.len());
    }

    /// The cores are found, not known, so they must come back as the real
    /// shared stretches.
    #[test]
    fn the_cores_are_the_stretches_the_two_vectors_actually_share() {
        let Pair { entry, dest, .. } = pair();
        let g = recombine(&entry, &dest, "pEXP").unwrap();
        assert_eq!(g.cores.len(), 2);
        for core in &g.cores {
            assert!(core.len() >= MIN_CORE);
            let a = String::from_utf8(entry.seq.clone()).unwrap();
            let b = String::from_utf8(dest.seq.clone()).unwrap();
            let c = String::from_utf8(core.clone()).unwrap();
            assert!(a.contains(&c) && b.contains(&c), "a core has to be on both parents");
        }
        assert_ne!(g.cores[0], g.cores[1], "the two sites are not interchangeable");
    }

    /// The selection is half of Gateway, so a reaction that would put the
    /// toxin on the product has to say so rather than hand back a plasmid
    /// nothing will grow from.
    #[test]
    fn a_toxin_on_the_wrong_circle_is_called_out() {
        let Pair { entry, dest, .. } = pair();
        let good = recombine(&entry, &dest, "pEXP").unwrap();
        assert!(
            good.warnings.is_empty(),
            "a textbook reaction has nothing to warn about: {:?}",
            good.warnings
        );

        // Run it the other way round: now the gene's own vector is the
        // "destination", so the ccdB cassette lands on the product.
        let backwards = recombine(&dest, &entry, "pWRONG").unwrap();
        assert!(has(&backwards.product, "ccdB"));
        assert!(
            backwards.warnings.iter().any(|w| w.contains("nothing will grow")),
            "{:?}",
            backwards.warnings
        );
    }

    #[test]
    fn what_it_refuses() {
        let Pair { entry, dest, .. } = pair();

        // Nothing annotated: Ori will not go looking for att sites by eye.
        let bare = Plasmid { features: vec![], ..entry.clone() };
        let e = recombine(&bare, &dest, "x").unwrap_err();
        assert!(e.0.contains("no annotated att sites"), "{}", e.0);

        // attL against attL: both halves of the same reaction, which does
        // not run.
        let also_entry = pair().entry;
        let e = recombine(&entry, &also_entry, "x").unwrap_err();
        assert!(e.0.contains("no site pair can recombine"), "{}", e.0);

        // One pair only gives a fused circle, not a swap.
        let one_site = Plasmid {
            features: dest.features.iter().filter(|f| f.label != "attR2").cloned().collect(),
            ..dest.clone()
        };
        let e = recombine(&entry, &one_site, "x").unwrap_err();
        assert!(e.0.contains("only one pair"), "{}", e.0);

        // Labelled as partners but sharing nothing: the labels are not
        // believed over the bases.
        let liar = build(
            "pLIAR",
            &[
                ("misc_recomb", "attR1", filler(70, 90)),
                ("CDS", "ccdB", filler(300, 91)),
                ("misc_recomb", "attR2", filler(70, 92)),
                ("CDS", "AmpR", filler(500, 93)),
            ],
        );
        let e = recombine(&entry, &liar, "x").unwrap_err();
        assert!(e.0.contains("share no stretch"), "{}", e.0);
    }
}

#[cfg(test)]
mod reads_as_english {
    //! The verdict as somebody reads it, asserted whole.

    use super::*;

    #[test]
    fn the_verdict_says_what_moved_and_what_is_left() {
        let mut seed = 7u64;
        let mut filler = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(seed >> 33) as usize % 4]
                })
                .collect()
        };
        let (core1, core2) = (filler(20), filler(20));
        let mut f = |n: usize| filler(n);

        let mk = |name: &str, kind: &str, a: Vec<u8>, mid_label: &str, mid: Vec<u8>, b: Vec<u8>, marker: Vec<u8>, marker_label: &str| {
            let mut seq = Vec::new();
            let mut features = Vec::new();
            for (k, l, bases) in [
                ("misc_recomb", format!("att{kind}1"), a),
                ("CDS", mid_label.to_string(), mid),
                ("misc_recomb", format!("att{kind}2"), b),
                ("CDS", marker_label.to_string(), marker),
            ] {
                let at = seq.len();
                seq.extend_from_slice(&bases);
                features.push(Feature {
                    kind: k.into(),
                    label: l.clone(),
                    start: at,
                    end: seq.len(),
                    strand: Strand::Forward,
                    qualifiers: vec![("label".into(), l)],
                });
            }
            Plasmid { name: name.into(), description: String::new(), seq, circular: true, features }
        };

        let entry = mk(
            "pENTR-gene", "L",
            [f(25), core1.clone(), f(25)].concat(), "myGene", f(600),
            [f(25), core2.clone(), f(25)].concat(), f(800), "KanR",
        );
        let dest = mk(
            "pDEST", "R",
            [f(25), core1, f(25)].concat(), "ccdB", f(400),
            [f(25), core2, f(25)].concat(), f(900), "AmpR",
        );

        let g = recombine(&entry, &dest, "pEXP").unwrap();
        // The core lengths are not hardcoded: the core is the longest stretch
        // the two parents share, and a filler base next to it can match by
        // chance, so a 20 base core legitimately reads as 21. The sentence is
        // pinned; the measurement is allowed to be what it measured.
        assert_eq!(
            g.verdict(),
            format!(
                "LR reaction: {} bp moves onto pDEST's backbone, giving a {} bp expression clone and a {} bp by-product. Recombines at 2 cores of {} and {} bases.",
                g.insert_at.1 - g.insert_at.0,
                g.product.len(),
                g.byproduct.len(),
                g.cores[0].len(),
                g.cores[1].len(),
            )
        );
        assert!(g.cores.iter().all(|c| (20..=22).contains(&c.len())), "{:?}", g.cores.iter().map(|c| c.len()).collect::<Vec<_>>());
        assert!(g.product.description.starts_with("LR expression clone of pENTR-gene into pDEST"));
    }
}

#[cfg(test)]
mod the_fuzzy_edge_is_harmless {
    //! Why it does not matter that the core is measured rather than known.
    //!
    //! The core comes back as the longest stretch the two parents share, and
    //! a base of filler next to it can match by chance — so the crossover
    //! lands a base or two from where a supplier's datasheet would put it.
    //!
    //! That is safe, and for a reason worth writing down: **inside the core
    //! both parents read the same**, by the definition of a shared stretch.
    //! Joining parent A's left part to parent B's right part therefore gives
    //! the same molecule wherever in that stretch the join is made. A fuzzy
    //! crossover cannot produce a fuzzy product.

    #[test]
    fn cutting_anywhere_inside_a_shared_core_gives_the_same_molecule() {
        let core = b"TTTGTACAAAAAAGCAGGCT";
        let a = [b"AAAACCCC".as_slice(), core, b"GGGGTTTT".as_slice()].concat();
        let b = [b"TTTTGGGG".as_slice(), core, b"CCCCAAAA".as_slice()].concat();

        // Join a's front to b's back, cutting at every point in the core.
        let first = 8;
        let joins: Vec<Vec<u8>> = (0..=core.len())
            .map(|k| [&a[..first + k], &b[first + k..]].concat())
            .collect();
        for j in &joins {
            assert_eq!(j, &joins[0], "the join must not depend on where in the core it was made");
        }
    }
}

#[cfg(test)]
mod real_vectors {
    //! Against two real Gateway vectors, not fixtures.
    //!
    //! `tools/refs/pDONR221.gb` and `tools/refs/pDestTol2pA2.gb` are the
    //! files a bench actually opens (see `tools/refs/README.md` for where
    //! they came from). They are here because every synthetic fixture in
    //! this module shares one weakness: it was written by the same person as
    //! the parser, so it cannot disagree with it.
    //!
    //! These two already have, twice. `pDestTol2pA2` writes its qualifiers
    //! **unquoted** -- `/label=attR4`, not `/label="attR4"` -- which is legal
    //! GenBank and which a grep for `/label="` silently misses. And its sites
    //! are `attR4`/`attR3`, because it is a MultiSite vector: real files are
    //! not all the two-site textbook case.

    use super::*;

    fn load(name: &str) -> Plasmid {
        let path = format!("{}/../tools/refs/{name}.gb", env!("CARGO_MANIFEST_DIR"));
        let bytes = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
        Plasmid::parse(&bytes, name).unwrap_or_else(|e| panic!("{name} did not parse: {e}"))
    }

    /// The sites are found in a real supplier's file, and nothing else is
    /// mistaken for one.
    #[test]
    fn the_att_sites_of_two_real_vectors_are_read_correctly() {
        let donor = load("pDONR221");
        assert_eq!(donor.len(), 4762);
        assert!(donor.circular);
        let found: Vec<String> =
            sites(&donor).iter().map(|s| format!("{}{}", s.kind, s.number)).collect();
        assert_eq!(found, vec!["P1", "P2"], "pDONR221 is an attP1/attP2 donor");

        // `att1_shared` and `att2_shared` are the cores, annotated alongside
        // the sites. They must not be read as sites themselves -- "att1" has
        // no B, P, L or R, and that is the whole guard.
        assert!(donor.features.iter().any(|f| f.label == "att1_shared"));

        let dest = load("pDestTol2pA2");
        assert_eq!(dest.len(), 5883);
        let found: Vec<String> =
            sites(&dest).iter().map(|s| format!("{}{}", s.kind, s.number)).collect();
        assert_eq!(found, vec!["R3", "R4"], "a MultiSite destination, numbered 3 and 4");

        // Both carry the toxin that makes the selection work.
        for p in [&donor, &dest] {
            assert!(
                p.features.iter().any(|f| f.label.eq_ignore_ascii_case("ccdB")),
                "{} should carry ccdB",
                p.name
            );
        }
    }

    /// Two real vectors that do not react must be refused, and for the right
    /// reason. This is the true negative the synthetic tests cannot give:
    /// nobody chose these labels to make the test pass.
    #[test]
    fn two_real_vectors_that_cannot_react_are_refused() {
        let donor = load("pDONR221");
        let dest = load("pDestTol2pA2");
        // attP against attR is not a reaction, and 1/2 against 3/4 would not
        // pair even if it were.
        let e = recombine(&donor, &dest, "nope").unwrap_err();
        assert!(e.0.contains("no site pair can recombine"), "{}", e.0);
        assert!(e.0.contains("attP1"), "the message should name what it found: {}", e.0);
    }

    /// A BP reaction with a real donor.
    ///
    /// The other parent is built here, and that is not a shortcut: in a real
    /// BP the `attB` sites arrive on the primer tails somebody designed, so
    /// an `attB`-flanked molecule is synthetic in the laboratory too. What
    /// matters is that its cores are **pDONR221's own**, read out of the
    /// file's `att1_shared` and `att2_shared` features rather than typed in
    /// from a datasheet.
    #[test]
    fn a_real_donor_takes_a_gene_and_the_toxin_goes_with_the_by_product() {
        let donor = load("pDONR221");
        let core_of = |label: &str| {
            let f = donor.features.iter().find(|f| f.label == label).expect(label);
            donor.subseq(f.start, f.end)
        };
        let (core1, core2) = (core_of("att1_shared"), core_of("att2_shared"));
        assert!(core1.len() >= MIN_CORE && core2.len() >= MIN_CORE);

        // An expression-clone-shaped partner: attB1 - gene - attB2.
        let mut seed = 99u64;
        let mut filler = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(seed >> 33) as usize % 4]
                })
                .collect()
        };
        let gene = filler(750);
        let mut seq = Vec::new();
        let mut features = Vec::new();
        let put = |seq: &mut Vec<u8>, features: &mut Vec<Feature>, kind: &str, label: &str, bases: &[u8]| {
            let at = seq.len();
            seq.extend_from_slice(bases);
            features.push(Feature {
                kind: kind.into(),
                label: label.into(),
                start: at,
                end: seq.len(),
                strand: Strand::Forward,
                qualifiers: vec![("label".into(), label.into())],
            });
        };
        let b1 = [filler(5), core1.clone(), filler(5)].concat();
        let b2 = [filler(5), core2.clone(), filler(5)].concat();
        put(&mut seq, &mut features, "misc_recomb", "attB1", &b1);
        put(&mut seq, &mut features, "CDS", "myGene", &gene);
        put(&mut seq, &mut features, "misc_recomb", "attB2", &b2);
        put(&mut seq, &mut features, "CDS", "AmpR", &filler(850));
        let expression =
            Plasmid { name: "pEXP-myGene".into(), description: String::new(), seq, circular: true, features };

        let g = recombine(&expression, &donor, "pENTR-myGene").unwrap();
        assert_eq!(g.reaction, Reaction::Bp, "attB against attP is a BP reaction");

        // The entry clone: the gene, on the donor's kanamycin backbone,
        // with the toxin gone and attL sites in place of the attB ones.
        let product = String::from_utf8(g.product.seq.clone()).unwrap();
        assert!(product.contains(&String::from_utf8(gene).unwrap()), "the gene must come across");
        let labels: Vec<&str> = g.product.features.iter().map(|f| f.label.as_str()).collect();
        assert!(labels.contains(&"myGene"), "{labels:?}");
        assert!(labels.contains(&"kanR"), "on pDONR221's own marker: {labels:?}");
        assert!(!labels.contains(&"ccdB"), "the toxin must not survive here: {labels:?}");
        assert!(labels.contains(&"attL1") && labels.contains(&"attL2"), "{labels:?}");
        assert!(!labels.contains(&"attP1"), "a site that recombined is gone: {labels:?}");

        // The by-product carries the toxin, which is what kills it on the
        // plate -- so there is nothing to warn about.
        let by: Vec<&str> = g.byproduct.features.iter().map(|f| f.label.as_str()).collect();
        assert!(by.contains(&"ccdB"), "{by:?}");
        assert!(
            g.warnings.is_empty(),
            "a textbook BP against a real donor has nothing to warn about: {:?}",
            g.warnings
        );

        // Nothing is created or destroyed.
        assert_eq!(g.product.len() + g.byproduct.len(), expression.len() + donor.len());
    }
}
