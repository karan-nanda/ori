"""Generate `ori-core/src/enzyme_table.rs` from REBASE, via Biopython.

Ori carried 53 enzymes, transcribed by hand. Every one was verified correct
(`tools/enzyme_check.py`), but 53 is small enough that "my enzyme isn't in
there" is a day-one answer, and that loses a trial on its own.

This writes the table instead of typing it. What goes in:

* **Commercially available only** (`is_comm()`). An enzyme nobody sells is
  one nobody can use, and REBASE lists plenty of those.
* **One cut pair only.** The type IIG enzymes that cut on *both* sides of
  their site (BcgI and ten others) cannot be said in Ori's two offsets, so
  they are left out rather than written down wrongly.
* **Sites in Ori's alphabet** -- the IUPAC codes `dna::iupac_mask` knows.
* **Specific enough to mean anything**: `frequency() >= 256`, which is "cuts
  no more often than a four-base site would". That drops exactly nine
  enzymes, and they are the nine that would do damage. Five are
  methylation-dependent -- AbaSI, MspJI, FspEI, SgeI, LpnPI -- and REBASE
  gives their recognition site as a stub that does not mean what it looks
  like: AbaSI reads `C`, so taken at face value it cuts at every cytosine in
  the plasmid. They need a modified base to cut at all, which is context Ori
  does not have and cannot get from the sequence. The other four (CviJI,
  CviKI_1, FaiI, SetI) are real four-base degenerate cutters that would put
  65 sites on a 4 kb plasmid; nobody maps or clones with those, and leaving
  them in costs every other answer its clarity.

The offsets come from `fst5` and `fst3`, not from parsing `elucidate()`:
27 commercial enzymes have padding on the front of that string
(`N^CCWGG_N`), where counting letters would anchor the offset to the padding
rather than to the site and be silently wrong by one. In Ori's convention,
both offsets are counted from the first base of the recognition site:

    cut_top    = fst5
    cut_bottom = len(site) + fst3

which is checked here against all 53 values Ori carried before this, held in
`STAPLES` below, before anything is written. Those were transcribed by hand
and then verified against REBASE by cut position, so they are a real oracle
for the formula, and the generator refuses to write anything if it cannot
reproduce every one of them.

`STAPLES` does a second job. 523 of the 611 enzymes are interchangeable with
at least one other -- 611 names cover only 249 distinct cut behaviours, and
GATC alone is read by eight of them. Every ranked suggestion in Ori would
otherwise offer the same answer eight times over, which is worse than the
small catalogue was. So one enzyme per behaviour is marked as the
`prototype`, preferring a staple (those are the names on the tubes people
actually have), then the one the most suppliers sell, then the shortest
name. The rest stay in the table and stay findable by name -- a user who
owns DpnII must still see where it cuts -- they are just not offered twice.

REBASE is Roberts et al., Nucleic Acids Research; the table is reached
through Biopython's `Bio.Restriction`. Both are credited in the generated
file's header and in `NOTES.md`.

    uv run --no-project --with biopython python tools/gen_enzymes.py

Writes one file in the repo and prints what changed. Verify afterwards with:

    uv run --no-project --with biopython python tools/enzyme_check.py
"""
import re
import sys
from pathlib import Path

from Bio import Restriction
from Bio.Restriction import AllEnzymes

root = Path(__file__).resolve().parent.parent
out_path = root / "ori-core" / "src" / "enzyme_table.rs"

# The codes `dna::iupac_mask` maps to a non-zero mask.
ALPHABET = set("ACGTRYSWKMBDHVN")

# The 53 Ori carried before this file existed: transcribed by hand from
# supplier catalogues, then verified against REBASE cut position by cut
# position. Kept here as the oracle for the offset formula, and as the
# preference when several enzymes do the same thing.
STAPLES = {
    "AatII": ("GACGTC", 5, 1), "Acc65I": ("GGTACC", 1, 5), "AgeI": ("ACCGGT", 1, 5),
    "ApaI": ("GGGCCC", 5, 1), "AscI": ("GGCGCGCC", 2, 6), "AvrII": ("CCTAGG", 1, 5),
    "BamHI": ("GGATCC", 1, 5), "BbsI": ("GAAGAC", 8, 12), "BglII": ("AGATCT", 1, 5),
    "BsaI": ("GGTCTC", 7, 11), "BsiWI": ("CGTACG", 1, 5), "BsmBI": ("CGTCTC", 7, 11),
    "BspHI": ("TCATGA", 1, 5), "BsrGI": ("TGTACA", 1, 5), "BstBI": ("TTCGAA", 2, 4),
    "ClaI": ("ATCGAT", 2, 4), "DraI": ("TTTAAA", 3, 3), "EcoRI": ("GAATTC", 1, 5),
    "EcoRV": ("GATATC", 3, 3), "FseI": ("GGCCGGCC", 6, 2), "HindIII": ("AAGCTT", 1, 5),
    "HpaI": ("GTTAAC", 3, 3), "KpnI": ("GGTACC", 5, 1), "MfeI": ("CAATTG", 1, 5),
    "MluI": ("ACGCGT", 1, 5), "MscI": ("TGGCCA", 3, 3), "NcoI": ("CCATGG", 1, 5),
    "NdeI": ("CATATG", 2, 4), "NheI": ("GCTAGC", 1, 5), "NotI": ("GCGGCCGC", 2, 6),
    "NruI": ("TCGCGA", 3, 3), "NsiI": ("ATGCAT", 5, 1), "PacI": ("TTAATTAA", 5, 3),
    "PmeI": ("GTTTAAAC", 4, 4), "PstI": ("CTGCAG", 5, 1), "PvuI": ("CGATCG", 4, 2),
    "PvuII": ("CAGCTG", 3, 3), "SacI": ("GAGCTC", 5, 1), "SacII": ("CCGCGG", 4, 2),
    "SalI": ("GTCGAC", 1, 5), "SapI": ("GCTCTTC", 8, 11), "SbfI": ("CCTGCAGG", 6, 2),
    "ScaI": ("AGTACT", 3, 3), "SfiI": ("GGCCNNNNNGGCC", 8, 5), "SmaI": ("CCCGGG", 3, 3),
    "SpeI": ("ACTAGT", 1, 5), "SphI": ("GCATGC", 5, 1), "StuI": ("AGGCCT", 3, 3),
    "SwaI": ("ATTTAAAT", 4, 4), "XbaI": ("TCTAGA", 1, 5), "XhoI": ("CTCGAG", 1, 5),
    "XmaI": ("CCCGGG", 1, 5), "XmnI": ("GAANNNNTTC", 5, 5),
}



def offsets(e):
    """(site, cut_top, cut_bottom) in Ori's convention, or None."""
    if e.fst5 is None or e.fst3 is None:
        return None
    if getattr(e, "scd5", None) is not None:
        return None  # cuts on both sides; not sayable in two offsets
    site = e.site.upper()
    if not site or not set(site) <= ALPHABET:
        return None
    return site, e.fst5, len(site) + e.fst3


# ---- the formula, against the entries that were verified by hand ----------
hand = STAPLES
wrong = []
for name, want in sorted(hand.items()):
    e = getattr(Restriction, name, None)
    got = offsets(e) if e is not None else None
    if got != want:
        wrong.append(f"{name}: hand-entered {want}, formula gives {got}")
if wrong:
    print("the offset formula does not reproduce the verified entries, so nothing was written:")
    for w in wrong:
        print(f"  !! {w}")
    sys.exit(1)
print(f"formula reproduces all {len(hand)} hand-verified entries")

# ---- collect ---------------------------------------------------------------
rows = {}
skipped = {"not sold": 0, "cuts both sides": 0, "site or cut unusable": 0,
           "cuts too often to be specific": 0}
for e in AllEnzymes:
    name = str(e)
    if not e.is_comm():
        skipped["not sold"] += 1
        continue
    if getattr(e, "scd5", None) is not None:
        skipped["cuts both sides"] += 1
        continue
    got = offsets(e)
    if got is None:
        skipped["site or cut unusable"] += 1
        continue
    # See the note at the top: below this, the site is a stub standing in for
    # a modified base, or the enzyme cuts too often to tell anybody anything.
    if e.frequency() < 256:
        skipped["cuts too often to be specific"] += 1
        continue
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", name):
        skipped["site or cut unusable"] += 1
        continue
    rows[name] = got

# Every hand-entered enzyme must survive: losing one would quietly remove a
# site from a user's plasmid.
lost = sorted(set(hand) - set(rows))
if lost:
    sys.exit(f"these hand-entered enzymes would be dropped: {', '.join(lost)}")

# ---- one prototype per cut behaviour --------------------------------------
# Several enzymes doing exactly the same thing is the normal case, not the
# exception, so the ranked suggestions need a single one to offer. Preference:
# a staple (the name on the tube somebody already owns), then the one most
# suppliers sell, then the shortest name, then alphabetical so the choice
# never depends on dictionary order.
groups = {}
for name, behaviour in rows.items():
    groups.setdefault(behaviour, []).append(name)


def rank(name):
    e = getattr(Restriction, name)
    return (name not in STAPLES, -len(e.supplier_list()), len(name), name)


prototypes = {sorted(names, key=rank)[0] for names in groups.values()}
if not set(STAPLES) <= prototypes:
    # A staple losing to a non-staple would mean two staples in one group,
    # which is only true of Acc65I/KpnI -- and those differ in their offsets,
    # so they are not one group. Anything else is a bug in `rank`.
    beaten = sorted(set(STAPLES) - prototypes)
    print(f"note: staples not chosen as prototype: {', '.join(beaten)}")

# ---- write -----------------------------------------------------------------
lines = []
for name, (site, top, bottom) in sorted(rows.items(), key=lambda kv: kv[0].lower()):
    note = ""
    if name in ("Acc65I", "KpnI"):
        note = (
            "\n    // Acc65I and KpnI read the same site and leave the same four\n"
            "    // letters at opposite ends of the strands, so their fragments look\n"
            "    // compatible on paper and will not ligate -- and so they are two\n"
            "    // behaviours, not one, which is why both are prototypes.\n"
            "    // `ligate.rs` reads the product rather than a compatibility table.\n"
        )
    proto = "true " if name in prototypes else "false"
    lines.append(f'{note}    e("{name}", "{site}", {top}, {bottom}, {proto}),')

header = f'''//! The restriction enzyme catalogue — **generated, do not edit by hand**.
//!
//! Written by `tools/gen_enzymes.py` from REBASE, reached through
//! Biopython's `Bio.Restriction`. To change what is in here, change the
//! generator and run it:
//!
//! ```sh
//! uv run --no-project --with biopython python tools/gen_enzymes.py
//! uv run --no-project --with biopython python tools/enzyme_check.py
//! ```
//!
//! {len(rows)} enzymes: the commercially available ones with a single pair of
//! cut positions. An enzyme nobody sells is one nobody can use, and the type
//! IIG enzymes that cut on both sides of their site cannot be said in two
//! offsets, so they are left out rather than written down wrongly.
//!
//! {len(prototypes)} of them are marked `prototype`: one per distinct cut
//! behaviour, since 611 names cover only {len(groups)} of those and GATC alone is
//! read by eight. Ranked suggestions offer prototypes, so the same answer is
//! not given eight times over; every other name stays in the table and stays
//! findable, because somebody who owns DpnII still needs to see where it cuts.
//! See [`crate::enzymes::prototypes`] and [`crate::enzymes::alternatives`].
//!
//! Both offsets are counted from the first base of the recognition site, as
//! [`crate::enzymes::Enzyme`] documents. They come from REBASE's own `fst5`
//! and `fst3` rather than from parsing a cut-site diagram, and the generator
//! checks that formula against the 53 entries that were transcribed and
//! verified by hand before it writes anything.
//!
//! REBASE: Roberts RJ, Vincze T, Posfai J, Macelis D, *REBASE — a database
//! for DNA restriction and modification*, Nucleic Acids Research. Reached
//! through Biopython (Cock et al., Bioinformatics 2009).

use crate::enzymes::{{Enzyme, e}};

pub static ENZYMES: &[Enzyme] = &[
{chr(10).join(lines)}
];
'''

before = out_path.read_text(encoding="utf-8") if out_path.exists() else ""
out_path.write_text(header, encoding="utf-8", newline="\n")

was = len(re.findall(r'e\("\w+"', before))
print(f"wrote {out_path.relative_to(root)}: {len(rows)} enzymes (was {was})")
print("  left out: " + ", ".join(f"{v} {k}" for k, v in skipped.items()))

sites = {site for site, _, _ in rows.values()}
print(f"  {len(sites)} distinct recognition sites among them")
iupac = {s for s in sites if not set(s) <= set("ACGTN")}
print(f"  {len(iupac)} sites use an IUPAC code beyond N, e.g. {sorted(iupac)[:4]}")
print(f"  {len(groups)} distinct cut behaviours, so {len(prototypes)} prototypes"
      f" and {len(rows) - len(prototypes)} interchangeable with one of them")
