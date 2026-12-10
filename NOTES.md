# Where to pick up

Last updated: 2026-12-09

**2026-12-09, latest session: will anything be made from this?** The instruction was to get
cooking with the queue's top empty — tabs, the thing the last session named as next, were done —
so the choice was made between four directions and "a new answer-shaped feature" was picked, then
**A, the expression check**, out of three candidates. It is done: `express.rs`, 14 unit tests, a
second fold in the "This molecule" card, and `drive65.py`. See "Will anything be made from this?"
below. Measuring the sample files first killed the obvious design — there is no distance at which
a promoter stops driving a gene — and reading the output as sentences killed a Kozak check that
doubted a working selection marker. 516 core tests, 31 app tests, 65 browser scripts.

**2026-11-30, the session before: reads with nothing to check them against.** The instruction was
to pick up where we left off; of the four open items the previous session left, all four were
decisions rather than code, so the choice offered was between them and the small technical
leftovers. **Sanger assembly into contigs** was picked, and it is done: `contig.rs`, ten unit
tests, `drive61.py`, and an entry on the start screen. See "Reads with nothing to check them
against" below. It is pushed: <https://github.com/karan-nanda/ori>.

**Then "push it AND FIX THE BUGS", so a randomised sweep went looking for them and found two** — a contig with no read behind it, and a circle read right round whose
duplicated join was handed over in silence. Both are fixed, both have a test that bites, and the
sweep is kept. See "Two bugs a random sweep found" below.

**Then "expand it to more plasmids", which meant two things: several open at once, and more
starter samples.** The samples are done — five instead of two, covering five different jobs,
and the test written for them found that the `pUC19` button had been opening a blank map since
the first commit. See "Five starter samples" below. Tabs are the next piece of work.

The thing to carry out of it is that **this file's reason for not building it was half right**.
"Verification answers the question assembly was a means to" is true of every user who arrives
with a design, and silently assumed there is always one. The feature that came out is not the
assembly SnapGene has; it is the one Ori can defend — a contig that carries its own weaknesses
as annotations on the molecule, because the one thing that makes it different from a deposited
sequence is that nothing has checked it.

Two older lessons turned up again, both within a day of first being written down. **A guard
nothing exercises is not a guard**: deleting the overlap floor altogether left all eight tests
passing, because the aligner had been refusing every example by itself. **An annotation nobody
can see is not an annotation**: a disagreement is one base and the feature list hides anything
under 20 bp, so the one thing that must be seen was behind a checkbox. Both are fixed and both
are written up below.

**The tree is clean.** 502 core tests, 31 `ori-app` tests, 63 browser scripts, suite run end to
end at 61/61 — `drive10` failed on the first pass for a reason that was not Ori's: `dx serve`
rebuilt mid-run because a Rust file was edited while the suite was in flight, which `runall.py`'s
own docstring warns about. It passes on its own.

The four open items from the previous session are **unchanged**, since none of them is code:
the auto-annotation catalogue licence, code signing, a named security contact, and whether Ori
ever grows a server.

**2026-11-29: the repo went public, and every everyday cloning method is now
built.** The instruction was to pick up where we left off and put Ori on GitHub, then "add
in-fusion", "add gateway next", "add TA next" and "now lets do auto-annotation lets try it out".

**Ori is public at <https://github.com/karan-nanda/ori>** (MIT). Before it went up, the Windows
user name was taken out of `NOTES.md`; one older commit from 2026-11-18 still carries it in its
diff, left alone deliberately because rewriting history would change every later commit ID and
this file cites hundreds of them. Private vulnerability reporting, secret scanning and push
protection are on, and `SECURITY.md` now points at the advisory form while still refusing to
state a response time nobody is rostered to meet. The README was years out of date in dog years
— it offered Gibson, `.dna` import and the linear view as unchecked roadmap items, all long
shipped, and claimed 52 enzymes against the catalogue's 603 — so it was rewritten around the
questions Ori answers, with three screenshots taken from the running app by `tools/e2e/shots.py`.
**Regenerate them with that script rather than by hand**, so a screenshot cannot drift from the
app without the script failing first.

**Four features, and the two most valuable things in the session were not features.**

- **In-Fusion** (`infusion.rs`). Deliberately *not* `assembly::Method::InFusion`, though it is
  Gibson's chemistry: `assembly::Fragment` is bare bases with no ends, so it cannot see the
  vector's overhang, and with PstI's 3′ overhang an arm measured off the duplex is four bases
  out — a primer that looks perfect on a map and anneals to nothing.
- **Gateway** (`gateway.rs`). This file twice said it could not be built; both notes were wrong
  and are now corrected. It needs no sequence database, because a Gateway vector ships with its
  att sites annotated — Ori reads them off the file and derives the crossover from the stretch
  the two partners share. Two real vectors live in `tools/refs/` and caught two things no
  fixture would: **unquoted GenBank qualifiers** (`/label=attR4`) and **MultiSite numbering**
  (sites 3 and 4, not 1 and 2).
- **TA** (`ta.rs`), which looked trivial and **found a four-day-old bug in shared code**:
  `ligate::End::joins` compared overhangs for *equality* when two strands anneal by *reverse
  complement*. Invisible because every palindromic site's overhang is its own revcomp — GATC,
  AATT, TGCA, GTAC — and those are the only enzymes anybody had written a test about. **All 471
  tests passed before the fix and all 471 after.**
- **Auto-annotation** (`annotate.rs`), half of it: parts named out of the user's **own library**,
  as measurements with their source. The licensing decision is untouched — see below.

**The two things worth carrying forward are about testing, not biology.**

*A test written about a convenient example proves nothing about the rule.* The `joins` bug
survived because every test used a self-complementary overhang. Its replacement runs over the
**whole catalogue** and asserts it actually met an asymmetric overhang, so it cannot quietly
decay into proving nothing. Write guards that way, and check they bite by breaking the code.

*An annotation nobody can see is not an annotation.* Gateway's junction feature was wrong twice
— zero-length (which Ori reads on a circle as the **whole molecule**, so it labelled all 3,292
bases `attL1`) and then core-only at 14 bp, under the 20 bp the feature list hides by default.
Unit tests asserting the label existed passed both times. Only reading the panel a person reads
caught it. The same pattern caught auto-annotation reporting "covering 164% of mystery.gb".

**Nothing is half-finished and the tree is clean.** 489 core tests, 30 `ori-app` tests, 60
browser scripts, suite run end to end at 60/60.

**Next, and all four are decisions rather than code:**

1. **The auto-annotation catalogue.** Half the feature is built and needs nobody's permission.
   The other half — recognising a part in a file with no relatives on the user's own bench —
   needs a public catalogue of named parts, and the only compiled one is GPL-3.0 and
   SnapGene-derived, which cannot go into an MIT app. Unchanged since 2026-11-13. The unchecked
   lead is whether GenoLIB's original 2015 dataset can be had separately from pLannotate's
   compilation of it.
2. **Code signing**, so Windows stops warning on the installer.
3. **A named security contact with a response time.** The channel now exists; the person does not.
4. **Whether Ori ever grows a server**, which is really the SSO and signed-revisions question.
   Both are the first piece of infrastructure Ori has ever needed, and the end of "nothing leaves
   the building".

Everything technical that is still open is small and written up in its own section below: a
watched folder instead of download-and-upload for team sync, and the rescue follow-ups.

**2026-11-20: the numbers were double-checked against somebody else's, and they
hold.** The user's instruction was "double check everything, add more features, check for bugs —
I want people to use Ori over SnapGene", and the checking came first, since a bug found after a
feature lands is a feature rebuilt. Four new cross-checks (`7e2638c`, `96d97ed`, `45cce7e`,
`ab788b7`), all in the shape that has found more real bugs in Ori than its own tests have: every
CDS translation against its depositor's `/translation`, all 53 enzymes and 5,081 digests against
REBASE, 8,310 melting temperatures against Biopython *and* against Primer3's own source, and
every file round-tripped out through Ori and read back by Biopython. See "The codon usage tables
have the same kind of check" for all four and what each one is for.

**No bug was found in Ori by any of them.** One was found in Biopython (`catalyse` miscounts a
type IIS fragment across the origin), and one open question was closed properly: Ori's Tm is
1–2 °C below Biopython's defaults, and reading `oligotm.c` showed Ori matches Primer3 term for
term and Biopython's default is the odd one out. Written down so nobody "fixes" it later. Also
`b171a67`: clippy clean across the workspace, so the next real warning is visible.

**The catalogue is now 603 enzymes** (`285d36d`, `cc06979`), generated from REBASE by
`tools/gen_enzymes.py` and verified entry by entry — the user chose to expand it. See "The enzyme
catalogue" below for what is left out and why, the three bugs the expansion found, and the
prototype idea that keeps the ranked lists readable.

**Primer hairpins: the engine is built and measured** (`ae4f012`, `8692a96`), from the published
literature rather than from Primer3, which is GPL-2.0 and must not be built on. See "Does this
primer fold?" below for the numbers, the four things the measurement decided, and what is left:
the self-dimer search, the UI, and a browser check.

**The old note, kept because the decision behind it still binds:**

1. ~~**Primer hairpins and self-dimers are not checked at all**~~ — `primer.rs` has Tm, GC and a 3'
   GC clamp, and nothing about a primer folding on itself or on another copy of itself. This is
   the largest *real* gap found, and it matters most in the sequencing walk, which designs a
   whole set automatically: a primer that hairpins at the annealing temperature simply fails,
   after the user has paid for it. The reference implementation is Primer3's `thal`, reachable
   as `primer3-py` (`calc_hairpin`, `calc_homodimer`) — a package download, which `CLAUDE.md`
   says to ask about first, so it was not installed. Without a way to verify it, a hairpin model
   would be Ori inventing numbers, which is the one thing it does not do.

Where the last session got to: seven tools on top of the map, each with its own core module and
tests — `65fb8c8` find, `fd827c1` composition, `6308d28` codon optimisation, `d1c7913` silent cut
sites, `4df518a` excision, `866dc2b` selection export, `87b7792` the sequencing walk, and
`582ad16` the browser test that drives all seven. Then `b7bc0d3` map image export, `0757160` the
pasted-sequence fixes (linear by default, and topology as a control), and `240be98` Find hits
marked on the map, `3b8acc9` fixing a whole set of clashing overhangs at once, and `bdff4dc` the
refusal sentence saying each thing once. Then `746fc65` scoping auto-annotation and retiring the
fragment-order idea, and `7fee284` taking a fragment from another file. Then the sequencing walk
learned the other strand — and the browser check written for it turned up a real bug in the walk
that was already there: a linear molecule got 64 primers instead of 7, with its coverage reported
correctly the whole time. Both are in that one commit, since the fix is what makes the feature's
numbers mean anything.

Since then: **who Ori is for was decided — biotech and pharma teams, not universities.** Academic
labs expect free tools and buy slowly through procurement; industry pays for the same product at
several times the price, and buys on the things below rather than on features. That decision is
what orders "Next steps" now.

**2026-11-17 and 18 went on the team story, and it is now built end to end.** Four features, each
with its own core module, its own unit tests, and its own browser check:

- `72866da`, `d070e41` — **SnapGene `.dna` export**, binding sites included. A team will not adopt
  an editor that cannot hand files back to the one everybody else uses.
- `d0ceda1`, `c27e077` — **the library**: the constructs a browser keeps, shared as one
  multi-record GenBank file. See "The library".
- `a5904dd`, `88736db` — **version history**: what changed, when, who says they did it, and
  Restore. See "Version history".
- `b09d56f`, `814ae5a` — **two people on one library**: a team file on a shared drive that
  converges however the two of you interleave. See "Two people, one library".

Then, on 2026-11-18, **the paperwork started**: a security and data-handling write-up for a
buyer's reviewer (a Claude doc, not in the repo), and the first gap it named was closed in code —
"nothing leaves the machine" is now **enforced by the browser and proven by a test**, not merely
true. See "Nothing leaves the machine". Writing that test against `dx serve` turned up that the
*dev* page fetches a Google font on every load; the release build does not, which is why the check
runs against the release build.

**Then the direction changed: Ori is going to be a desktop app as well as a web page.** The
user's own picture of it was installed software whose work is saved as files on the computer,
not a page whose library lives in browser storage — and for the buyers above that is also the
easier story to tell IT. **Both** ship from one codebase (`--features desktop` vs the default
`web`). Step 1 is done: on the desktop the library, history and author name are **real files** in
`%APPDATA%\Ori`, written so a failed save never costs the last good one. See "The desktop app".

Step 2 is done too: on the desktop every Save and Export goes through a **native Save dialog**,
and `drive28.py` drives that real dialog (pywinauto) as well as checking every kind of file.

Step 3 as well: closing the desktop window over unsaved edits **asks first** (Yes / No /
Cancel), and closes on Yes only once a file has really been written (`drive29.py`).

Step 4 too: the desktop **Open dialog** knows where a file lives, so the notice names the path
and Save offers that file's own name in its own folder (`drive30.py`).

And nothing replaces a construct with unsaved edits without asking any more — Open, a drop, a
sample, the library, Restore, the assembled plasmid, Home — on the web and the desktop
(`Ori::replace_then`, `drive31.py`).

And the protein model now **ships with Ori**: scoring works offline, and the page contacts no host
but its own — `OUTSIDE_HOSTS` is empty and a test keeps it so (`drive32.py`). After cloning, run
`python tools/fetch_protein_model.py` once (the 59 MB of files are pinned by hash, not committed).

Step 6 as well: the desktop window opens at a size that holds the layout, with Ori's own icon and
no stray menu, and `dx bundle` makes an MSI that installs as **"Ori"** — checked by reading the
MSI, not by installing it (the C: rule). See "The installer".

Nothing is half-finished and the tree is clean. **Next:** the desktop list is done. The security
write-up now exists and covers the desktop app — `SECURITY.md`, 2026-11-23, see "The write-up a
reviewer reads". What a buyer would still trip on is down to decisions nobody can make in code:
the installer is **unsigned** (Windows SmartScreen warns on first run), and there is no published
security contact or disclosure policy. Both are named as open items in the write-up itself rather
than left for a reviewer to notice.

Four things those four features turned up, all older than them, and the first is the one that
would have embarrassed us: **Biopython could not read a single GenBank file Ori had ever
written** (the LOCUS line stopped short of the date columns). Also: a file holding several
constructs loaded only the first, silently; an empty description grew a "." on every round trip;
and `Feature::label` is derived from the `/label` qualifier and is silently lost when a feature
is built in code without it.

## State right now

Working and tested:
- **map as a circle or a straight line**, with fluid zoom and pan (60 fps). A linear molecule
  opens as a line and a circular one as a ring; the toggle in the map's corner overrides either.
  Unrolling a circular plasmid splits features through the origin into a piece at each end.
  The ring is capped in height so the sequence view below stays on screen without scrolling,
  and its card shrinks to the circle rather than leaving an empty band beside it.
- fixed-size labels
- drag-to-select, in either view. A plain click on empty map, or Escape, clears the highlight;
  a drag, a pan, or the pointer leaving the map all keep it.
- **603 enzymes** (REBASE, generated and verified — see "The enzyme catalogue"), ORFs, primers
  with Tm, digest and gel. The Enzymes tab is a search rather than a scroll: one row per distinct
  cut, saying what it stands in for.
- **editing** with annotations kept in sync, undo/redo, GenBank and FASTA export
- **base-level sequence view** under the map: both strands, cut sites, feature bars, CDS translations.
  Click a base, drag or Shift-click to extend. Map selections scroll it to the selection.
- **Gibson / Golden Gate assembly**: stage fragments, design the primers, check the junctions,
  and open the assembled plasmid. Staged fragments survive opening another file, so pieces from
  several plasmids can be combined.
- **Every everyday cloning method**, each building the real product with the vector's own
  annotations on it rather than a nameless circle: **restriction** (`ligate.rs`), **In-Fusion**
  (`infusion.rs`, two primers copying the cut ends), **Gateway** (`gateway.rs`, BP and LR, att
  sites read off the file's own annotations) and **TA** (`ta.rs`, both ways round, with the
  digest that tells them apart). Nothing on SnapGene's cloning list is missing; each has its own
  section below.
- **Several constructs open at once** (`tabs.rs`): a strip of tabs, each with its own selection,
  undo history and unsaved state. Opening still replaces what is on screen and still asks; the
  `+` beside Open puts the next one in a tab of its own. Any unsaved tab guards the window,
  whether or not it is the one being looked at.
- **Joining sequencing reads into a sequence** (`contig.rs`), for a tube with no file at all —
  on the start screen, since it is the one route into Ori that starts without a molecule. The
  contig opens as a construct carrying its own weaknesses as annotations: where each read sat,
  every stretch one read reached, and every base the reads disagreed about.
- **Whether anything would be expressed** (`express.rs`): per coding part, what drives it and how
  far away, no start codon, a stop codon inside it, an RBS at an impossible spacing, a tag out of
  frame. Folded into the "This molecule" card. It says nothing at all about a file that annotates
  no promoter, invents no ribosome binding site and recognises no promoter by name — every one of
  those refusals is measured rather than assumed, in its section below.
- **Naming the parts of an unannotated file** (`annotate.rs`) against the user's own library,
  reported as a measurement with its source — never a bare label. This is half of
  auto-annotation; the public-catalogue half is still a licensing decision.
- **Junction shifting**: a Golden Gate overhang that would misligate is not only warned about —
  Ori offers the nearest positions the junction could sit at instead, one click each. Moving a
  junction trades bases between the two fragments either side and leaves the product identical,
  which is what makes it safe to offer. When more than one junction clashes, `assembly::clean_set`
  searches for an arrangement that clears them all at once, since one at a time can be a dead end.
  See "Overhangs" below.
- **SnapGene `.dna` import and export**: reading gives the features (including ones through the
  origin), the description, and the primers saved in the file, which the Primers tab lists.
  Writing (`snapgene::to_snapgene`, the toolbar's **.dna**) puts all of that back, with Ori's own
  feature colours, and counts as a save that clears "edited" because the annotations survive it.
  The name is the *file's*, not a field inside it, so the reader now strips `.dna` from it — or
  saving a file again would write `x.dna.dna`. See "Writing .dna" below.
- **Protein tolerance strip**: an opt-in track under the translations in the sequence view
  showing which residues evolution has held fixed — under the inferred frames of an unannotated
  sequence as much as under annotated CDSs. Off until the user clicks it, because the first use
  downloads ~37 MB of model. See "Protein scoring" below.
- **Home**: the wordmark and a `⌂` button both go back to the start screen, confirming first if
  there are unsaved edits. Staged assembly fragments survive it on purpose.
- **Domestication**: with Golden Gate chosen, any staged fragment holding an internal site of the
  chosen enzyme gets a one-click fix that mutates the site away. Inside a CDS the change is always
  silent and picks the synonymous codon the chosen host reads most often; elsewhere it's reported
  as being in a named feature (risky) or in bare DNA. A site with no safe change is left alone and
  says why.
- **Codon usage for eight hosts** (*E. coli*, yeast, *Pichia*, *B. subtilis*, human, CHO, Sf9,
  *Arabidopsis*), picked from a dropdown beside Domestication. It changes which silent codon wins,
  never whether a site can be cleared. See "Codon usage" below.
- **Inferred reading frames**: a sequence with no CDS annotated — anything pasted — has its own
  open reading frames (≥ 60 codons, either strand) read as coding, so a pasted gene is
  domesticated silently, ranked by the host, and rescued by the model like an annotated one. The
  card names the frames it inferred. See "Pasted sequences" below.
- **Domestication rescue**: when nothing silent clears a site, the protein model is asked what else
  would fit and the answers are offered one at a time, each with its numbers. The offers are never
  applied in bulk — they're kept out of `Plan::seq` and `Plan::changes` entirely, so there is no
  code path that could. See "Rescue" below.
- **Find** (its own tab): a motif as bases — both strands, through the origin, IUPAC codes in the
  pattern, a mismatch budget — or as residues across all six frames, annotated or not. Clicking a
  hit selects it. See "Searching" below.
- **Composition**: base counts, GC, AT, GC skew and molecular weight for the selection, plus the
  single-stranded weight and a Tm when it's short enough to order. With nothing selected the card
  carries the whole molecule's composition and names its AT-richest and GC-richest windows, each a
  button that selects that region.
- **Codon optimisation**: a coding selection gets its codon adaptation index for the chosen host
  and a one-click rewrite into that host's favourite synonyms. The protein is identical by
  construction; the stop codon and clipped frames are left alone. See "Codon usage" below.
- **Silent cut sites**: the inverse of domestication. Write an enzyme's site *into* a gene by
  moving the third base of a codon or two, with every candidate confirmed by `find_sites` and the
  protein unchanged. The picker says how often each enzyme already cuts, since uniqueness is the
  thing this can't know. See "Silent sites" below.
- **Excision**: with something selected, the Enzymes tab lists the two-cut digests that release it
  whole — fragment size, padding either side, and a button that loads those enzymes into the
  virtual digest and shows the gel.
- **Selection export**: Copy DNA, Copy ⇄ (reverse complement), Copy protein, and Save FASTA for
  just the selection.
- **Sequencing walk**: in the Primers tab, a set of primers spaced so every base is read, each
  checked for binding exactly once, with an order sheet to copy. "Both strands" designs a second
  set facing the other way, so every base is read by two traces that had to agree, and the summary
  says which of the three things it got — every base unread, read once, or read both ways. The
  primers saved in the file are counted as free coverage where they bind exactly once, marked
  "have it", and left off the order sheet. See "Sequencing" below.
- **Is my construct right?** The traces come back and Ori gives a *verdict* — confirmed, differs,
  not fully read, or nothing placed — with everything it rests on underneath: each read placed and
  trimmed by its own quality scores, coverage on each strand, every difference named for what it
  does to the protein, and the peaks behind any call on a click. This is the edge over SnapGene,
  which shows an alignment and leaves the judgement to you. See "Is my construct right?" below.
- **Which colony should I pick?** Drop in a whole plate's traces at once and Ori groups them by
  file name, judges each colony, and names the one to grow — or says none of them, which is a
  real answer. A half-read colony that reaches the top is told it is there by default, because a
  careless ranking picks the colony nobody sequenced. Clicking a colony opens its own evidence.
  See "Which colony should I pick?" below.
- **Is this the same construct?** A sequence from a vendor, a collaborator or a folder nobody
  remembers, against the molecule on screen — and the answer a diff cannot give: *the same
  molecule, written from a different start point*, or read on the other strand. A circular plasmid
  has no first base, so a tool that reports three thousand differences over it has answered a
  question nobody asked. See "Is this the same construct?" below.
- **Then what is it?** When a construct is not what its label says, it is usually something else
  on the same bench — so Ori names which one out of the library, from a sequence or from the
  traces. Only ever what it would stand behind: a ranked list with a wrong answer at the top of it
  is worse than no list. See "Then what is it?" below.
- **Records to keep**: the sequencing verdict and any comparison each download as a plain-text
  record for a batch file — naming the exact sequences by fingerprint rather than by name, listing
  every unread stretch by position, carrying the standard it judged by, and admitting what it is
  not (not signed; and a comparison is not a check of anything physical). A check also lands on
  the construct's own timeline, and the library ticks what passed. See "The record" and "A
  comparison somebody can file" below.
- **Map image export**: SVG (vector, for a figure) or PNG at 2x (for a slide), from the group in
  the map's bottom corner. Always the whole map, whatever the current zoom. **Plain** leaves out
  the selection and any Find marks. See "Exporting the map" below.
- **Topology as a control**: the word "circular"/"linear" in the title bar is a button, and it
  changes the molecule rather than the drawing — which enzyme sites, ORFs and reading frames exist
  at all. Bare pasted bases load as *linear* now (a FASTA file still loads circular), and the
  notice says which was assumed. See "Pasted sequences" below.
- **Find hits on the map**: every hit of the current motif is marked on the DNA, clickable, and
  removed when the box is emptied.
- **The library**: the constructs this browser keeps, in their own tab. Add the one on screen,
  open one back, search them, read in a file somebody else exported, and export the lot as a
  single multi-record GenBank file. It is held in `localStorage` and survives a reload; it is
  never uploaded anywhere, which is the thing a hosted editor can't say. Adding never overwrites:
  the same construct twice is recognised, and a *different* one under a name already taken goes
  in under a free name. See "The library" below.
- **Version history**: what changed in a construct, when, and who says they did it, in the
  Library tab's second list. Every change to the library leaves a revision holding the whole
  construct, with the difference written out in English ("made linear", "tet 6 bp shorter"), so
  a deleted or overwritten construct can be put back with one button. See "Version history".
- **Two people on one library**: a team file — the library and its history in one GenBank file —
  that both of you sync with off a shared drive. Converges whatever order you work and sync in:
  the later edit wins, deletions travel, disagreements keep both copies, and nothing is ever
  destroyed because the version that lost is still in the history. No server, no account.
  See "Two people, one library".
- **A fragment from another file**: the Assembly tab reads a donor file for its parts without
  opening it, so the plasmid on screen stays put. Pick the whole molecule or any feature big
  enough to be a fragment; annotations come along and end up on the product.

- **Will this primer work?** A primer that folds back over its own 3′ end cannot be extended;
  two copies that pair with each other copy each other into primer-dimer; and a forward and
  reverse that anneal to each other do the same thing to a PCR. None of the three shows in a
  melting temperature. Ori says so in the Primers tab — in sentences that carry the consequence,
  over a whole sequencing walk at once, and for a designed pair as a pair. It never says a
  primer is *clean*. See "Does this primer fold, or pair with itself?".
- **Which digest tells these apart?** Tick two or more constructs in the Library and Ori names
  the single enzyme whose gel separates them — judged as a gel rather than as a list of sizes, so
  4.0 kb against 4.3 kb is one band, a doublet is one band, and an uncut lane is the last answer
  offered rather than the first, because an empty lane is what a failed digest looks like too. The
  enzyme it names loads into the Digest tab with one press. Or ask the same question of a **PCR**
  you already have primers for — the colony screen everybody runs — and Ori says what band each
  construct would give, and whether a gel could tell those results apart at all. See "Which digest
  tells these apart?".
- **What will this PCR make?** The primers in the freezer against the molecule on screen: every
  place each one anneals by its 3′ end, every product the pair would make, and the size of the
  band to expect — at a stated annealing temperature, which is an input because it is what
  decides which sites fire. Two products is the answer that explains a gel with two bands, and it
  names the primer that anneals twice rather than leaving somebody to work it out. A verdict about
  the **template**, which is the half neither the primer's Tm nor its folding can see. See "What
  will this PCR make?".
- **will these two parts read as one protein?** (`fusion.rs`) The frame across a junction and
  any stop codon in the way, for the pair you name or the pairs the file itself says were meant
  to join. It refuses to guess which parts you meant — a CDS annotated with its own terminator is
  a finished protein, so a plasmid's own genes are never reported as broken fusions. See "Will
  these two parts read as one protein?".
- **will a vendor make this?** (`synthesis.rs`) Under any selection over 100 bases: the GC
  windows, homopolymers, direct repeats and non-bases that hold a synthesis order up, each one
  selectable, against limits that are the user's own and printed in the verdict. It says what
  usually gets reviewed, never what a vendor will accept, and it rewrites nothing. See "Will a
  vendor make this as written?".
- **restriction cloning keeps the vector's annotations** (`ligate.rs`). The product used to be a
  nameless circle; it now carries the genes of both pieces, moved to where they ended up and
  reversed with an insert that goes in backwards, and anything the digest cut through is marked as
  part of itself and named in the notice. See "The product keeps the vector's annotations".
- **a security write-up a buyer's reviewer can check** (`SECURITY.md`): where data lives, that
  nothing leaves the machine and what enforces it, the audit trail's one real limit, the supply
  chain, and the three things still open. Its claims are compared against the code by a test, so
  it cannot drift. Plus the `LICENSE` file the manifests had been claiming all along. See "The
  write-up a reviewer reads".

Tests:
- `cargo test -p ori-core`: 445 pass
- `cargo test -p ori-app --no-default-features`: 30 pass
- `cargo clippy --workspace --all-targets`: clean, no warnings (2026-11-23)
- The browser tests in `tools/e2e/`: **56 of 56 pass**, run together by `python runall.py`
  **the whole suite run end to end on 2026-11-23**, after pcr.rs and screen.rs. Run them that way — the first
  full run in a while found **seven** that had been
  failing silently, six of them for days and one since the day it was written. Do not edit any
  Rust while it runs: `dx serve` rebuilds underneath it and fails whichever script is in flight.
- Cross-checks against readers and programs that aren't Ori's, none of them in `cargo test`:
  `prot_check.py`, `enzyme_check.py`, `tm_check.py`, `roundtrip_check.py`, `trace_check.py`,
  `snapgene_check.py`, `codon_check.py`, `thermo_check.py`, `oligo_check.py`,
  `dimer_check.py`, plus `history_check.py` and `team_check.py` for the files Ori writes.
  All pass as of 2026-11-22.

Committed on `master` (initial commit `d685d31`, 2026-11-10). Commit after each feature.

## Next steps (in order)

**The desktop app comes first now** (decided 2026-11-18, see the top of this file). In order:

1. ~~The library, history and author as real files~~ — **done**.
2. ~~Save and Export through a native Save dialog~~ — **done**.
3. ~~Warn before closing with unsaved edits~~ — **done**.
4. ~~Opening files from disk through a native Open dialog~~ — **done**.
5. ~~The protein model bundled, so scoring works offline~~ — **done**, and `OUTSIDE_HOSTS` is empty.
6. ~~A window that fits, and an installer~~ — **done** (see "The window" and "The installer").

Ori is aimed at biotech and pharma teams (see the top of this file). What such a team buys on,
roughly in the order it decides a trial:

- **It has to hand files back.** `.dna` export is **done**, binding sites included, **tailed
  primers too** (2026-11-18): `primer::find_annealed_sites` walks back from a primer's 3' end and
  reports the annealed stretch, so a primer carrying a restriction site or a Gibson arm gets a
  site covering the part that is really on the template. Nothing left open here.
- **Sequences must not leave the machine.** True, **enforced and tested**, and since 2026-11-18
  **without exception**: the protein model ships with Ori, so the Content-Security-Policy from
  `ori_core::privacy` admits the page's own origin and nothing else (`OUTSIDE_HOSTS` is empty;
  `the_page_contacts_nothing_but_itself` keeps it so). `drive26.py` records every request of a
  real session; `drive32.py` runs protein scoring with every outside request refused, in the
  browser and the desktop app.
- **Team features** are **done**: a library that is kept, searched and shared as one file; a
  history saying what changed, when and by whom, with Restore; and two people converging on one
  team file with no server and no account. See the three sections below. The file-not-a-service
  shape is the deliberate floor under all of it — a team shares through the drive or repo they
  already back up, and no sequence leaves the building.
- **An audit trail** is **done** (see "Version history"), with one honest limit to state to any
  buyer who asks: "who" is a name the user types and Ori verifies against nothing, because there
  is no server to verify it against. For a regulated team that is a label, not evidence. Making
  it evidence means signing revisions, which means keys, which means the first piece of
  infrastructure Ori has ever needed — think hard before agreeing to it, since it is also the
  thing that would end "nothing leaves the building".
- **Reading the sequencing back is done** (2026-11-19, see "Is my construct right?"). This was
  the one thing SnapGene does that Ori could not do at all — and it is built as a *verdict with
  evidence* rather than an alignment to squint at, which is the thing Ori can say and SnapGene
  cannot. **Comparing two sequences is done too** (2026-11-19, `compare.rs`), and in the same
  shape: a verdict, not an alignment — "the same molecule, written from a different start point"
  is an answer SnapGene's picture makes you work out for yourself. Since then it has gone past
  SnapGene's list rather than catching up with it: a mixed-up tube is **named out of the library**
  from either a sequence or its traces, a comparison **downloads as a record** that can be
  attached to a batch file, and a whole **plate of colonies** is judged at once with the one to
  pick named (2026-11-20, `colonies.rs`). That last one is the shape the work really has, and no
  tool on the market does it: they all verify one colony at a time and leave the decision — which
  is the whole job — on the bench. Sanger assembly into contigs — the last thing on SnapGene's
  list Ori could not do — landed on 2026-11-30 (`contig.rs`), not to catch up with that list but
  for the case verification cannot serve at all: reads of something there is no file for.
- **The everyday PCR question is answered** (2026-11-23, `pcr.rs`): what band will I see, and
  why did I get two or none. It is the third verdict-shaped answer after sequencing and
  comparison, and it completes the set around a primer — Tm (what to order), structure (will it
  work), and now the template (what it will make). The gap it closes is the one a user hits
  before any of the others: a PCR that went wrong is where most days go wrong.
- **The paperwork**: single sign-on, a security questionnaire, a support contact. Dull, nothing
  to do with the product, and deals close on it. Deferred past six features, and then **the
  questionnaire half was done** (2026-11-23, `SECURITY.md` and `LICENSE`; see "The write-up a
  reviewer reads"). What is left of this item is not writing but deciding: a code-signing
  certificate, a named security contact with a response time, and whether SSO or signed revisions
  are ever built — which is really the question of whether Ori keeps the no-server property.
  Those three are written down as open items in the write-up, which is the most a repository can
  do about them.
- **Syncing could be a watched folder rather than a download and an upload.** Pure ergonomics —
  the merge underneath is already right — so it is worth less than the paperwork above. The File
  System Access API (`showDirectoryPicker`, a handle kept in IndexedDB) is the route, and the
  reason it was not built: a native directory picker cannot be driven by Playwright, so it would
  be the first thing in Ori shipped without an automated check. Decide that trade deliberately.

The technical follow-ups below are still live, but none of them is what wins a team.

1. **Auto-annotation is half built** (2026-11-29, `annotate.rs`): parts are named out of the
   user's **own library**, as measurements with their source, which needs no curated library and
   nobody's licence. See "Naming parts by measuring them" below. What is still on hold is the
   other half — recognising a part in a file with no relatives on the bench, which needs a public
   catalogue — and **that is still a licensing decision, not a technical one**. Don't restart the
   old approach of harvesting features out of `tools/refs/`.
2. **Every everyday cloning method is now built**: restriction (2026-11-19), **In-Fusion**,
   **Gateway** and **TA** (all 2026-11-29, `infusion.rs`, `gateway.rs`, `ta.rs`), alongside
   Gibson and Golden Gate in `assembly.rs`. Nothing on SnapGene's cloning list is missing.
   Two corrections to what this item used to say: Gateway was *not* a day's work on `ligate.rs`
   (it cuts nothing and ligates nothing — it went on the annotations), and TA, which looked like
   the trivial one, is what found a four-day-old bug in `ligate::End::joins`. See their sections.
3. **Assembly follow-ups are done** (`7fee284`): a donor file is read for its fragments without
   being opened. The one judgement left is that the donor is forgotten on a tab switch, since it
   lives in the panel rather than in `AssemblyState` — fine for pick-file-pick-part-add, worth
   moving if the flow ever grows.
   - **"Pick a good order for the fragments" is not a thing to build, and the earlier note saying
     otherwise was wrong.** A junction's bases come from *one* fragment — Golden Gate from the
     downstream fragment's start, Gibson from the upstream fragment's end — so the set of overhangs
     (or arms) is whatever the fragments themselves begin and end with, in any order, and
     `overhang_clash` compares every overhang against every other rather than only its neighbours.
     Reordering therefore cannot clear a clash; what it does is build a different molecule.
     `reordering_the_fragments_is_a_different_plasmid_and_fixes_nothing` pins both halves of that
     so nobody spends an afternoon on it again. Moving a whole set of junctions (`3b8acc9`) is the
     fix that does work.
3. **Pasted-sequence follow-ups are done** (`0757160`): bare bases load linear, the topology in
   the title bar is a control, the ORF panel starts at `MIN_INFERRED_AA`, and the sequence view
   says whose reading its translations are. What's left is one judgement call — a paste is still
   never *asked* about, only told. If asking turns out to be better, it belongs on the welcome
   screen beside the textarea, not as a dialog after loading.
4. **New-tool follow-ups**. The sequencing walk is **done** — both strands, and the file's saved
   primers counted as free coverage. What's left:
   - ~~`excisions` requires a two-cut digest~~ — **done 2026-11-19** (`4a8f3ca`): the test is now
     whether you can tell which band is yours, not how many cuts there are.
   - The map export's plain figure is **done** (the Plain toggle).
5. **Rescue follow-ups**, none of them urgent:
   - A rescue inside a *frozen* stretch is never offered, because frozen bases are skipped before
     anything is classified. That is right for a junction overhang, but it means a site that sits
     in a fragment's last four bases is a dead end with nothing to say about it. Telling the user
     "move the junction" would be more use than silence.
   - A base that would change *two* overlapping CDSs at once is refused outright rather than
     offered with both sets of numbers. Deliberate — see `classify` — but it could be revisited.
   - The masked passes are serialised behind one `busy` flag shared with the strip, so turning the
     strip on while the Assembly tab is measuring makes both wait. Fine in practice; a queue with
     priorities would be better.

Smaller loose ends:
- **Done since**: "edited" is now a position in the history rather than a latch, so undoing back to
  the loaded state clears it (`clean_at` in `main.rs`); undoing a topology change moves the map
  back with the molecule; and opening a file clears the Primers tab's walk.
- **Done 2026-11-19** (see "Editing polish" below): a Delete leaves a cursor where the bases
  were; clicking a residue selects that codon rather than the whole CDS; a notice that is only a
  receipt goes by itself while one reporting a consequence or a refusal waits.
- The undo history stores whole plasmid copies. That's fine for plasmids, but would get heavy for 100 kb+ sequences.
- The sequence view renders every row (no virtualisation). Fine for plasmids; 100 kb+ would want it.
- `ori-core/Cargo.lock` is a stray; the workspace uses the root `Cargo.lock`.
- GenBank export used to truncate the LOCUS name to 16 characters (`SYNPBR322_assembly` reopened
  as `SYNPBR322_assemb`). It no longer does, since in a library a renamed construct is a lost
  one; `Library::over_long_names` flags the ones that are out of spec. A long name does push the
  rest of the LOCUS line right, and a reader that indexes into those columns rather than
  splitting them can then miss the topology — Biopython reports `None` for such a record.
- Assembly always puts the fragments in the staged order; there's no "find the best order" step.
- A SnapGene feature with no `directionality` imports as `Strand::None` and draws as a blunt arc,
  but GenBank can't say "no strand" (a plain location means the top strand), so it comes back as
  forward after an export and re-import. That's the format, not a bug.
- The line view caps labels at 10 rows a side (`MAX_LABEL_ROWS`); past that they're dropped, the
  same way the ring drops labels that won't fit down its sides.
- ORFs have no labels in either view, only bars.
- A long sequence on one line is heavily compressed. Zoom works, but there's no "wrap the line
  over several rows" view like the base-level one.
- Only the first 4 of the ~20 SnapGene packet types are read, and 5 are written. Alignments, the
  edit history and custom enzyme sets are skipped, and several of those are xz-compressed if
  they're ever wanted. A `.dna` Ori wrote therefore opens with no enzyme set chosen and no
  methylation claimed; SnapGene fills those in itself.
- A `.dna` Ori wrote has not been opened in SnapGene itself — nobody here has a licence. It
  matches the structure of files SnapGene wrote and Biopython reads it back correctly
  (`drive22.py`), which is as far as the checks can go.

## Running it

```sh
cd ori-app
dx serve --platform web --port 8080      # http://localhost:8080/?sample=pbr322
```

The dx CLI 0.7.10 needs rustc ≥ 1.88 (`rustup update stable`).

Every `dx` command runs with `DX_HOME` on D: (see `D:\RUST BIO\CLAUDE.md`): without it, dx writes
its usage stats and downloaded tools to `%USERPROFILE%\.dx`, which it had been doing until
2026-11-18.

The desktop app is the same code with the `desktop` feature:

```sh
cd ori-app
dx build --platform desktop        # target/dx/ori/debug/windows/app/ori.exe
dx serve --platform desktop        # or run it with hot reload
```

`ORI_DATA_DIR=<absolute path>` points it at a different data folder (the browser check uses a
fresh one per run). To drive it with Playwright, start it with
`WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS=--remote-debugging-port=<port>` and
`connect_over_cdp` — WebView2 is Chromium, so the usual locators work.

To run the browser tests, start dx serve first, then:

```sh
cd tools/e2e
uv run --no-project --with playwright python drive3.py <screenshot-dir>
```

Every script imports `ondrive.py` first (nothing on C:, see "Gotchas") and runs **Playwright's own
headless Chromium**, installed once on D: —
`PLAYWRIGHT_BROWSERS_PATH="D:/RUST BIO/scratch/ms-playwright" uv run --no-project --with playwright playwright install chromium-headless-shell`.
Not the system Edge they used before 2026-11-18: a full desktop browser registers itself with
Windows as it starts (a jump list in `Recent\CustomDestinations`, an entry touched in
Downloads), measured by `D:\RUST BIO\scratch\cdiff.ps1` around one run. The whole suite passed
unchanged on the new browser, the protein model included.

| script | covers |
|---|---|
| `drive.py` | zoom and pan frame timing |
| `drive2.py` | fixed-size labels, drag-select, click/Escape to clear |
| `drive3.py` | edit, undo/redo, annotate, save/reopen |
| `drive4.py` | sequence view: wrap, click/shift/drag select, map sync, delete, re-wrap |
| `drive5.py` | assembly: stage fragments, Gibson + Golden Gate, build and round-trip |
| `drive6.py` | SnapGene import: features, saved primers, GenBank round-trip |
| `drive7.py` | the line view: topology on open, the toggle, split features, drag-select |
| `drive8.py` | domestication: internal sites found, silently mutated, warning cleared |
| `drive9.py` | protein tolerance strip (slow: downloads the model) |
| `drive10.py` | domestication rescue: a site with no silent fix, and what's offered (slow, as drive9) |
| `drive11.py` | junction shifting: two fragments sharing an overhang, and moving the join |
| `drive12.py` | codon usage host: the same site domesticated for each of the eight organisms |
| `drive13.py` | pasted sequences: a synthetic gene domesticated, the host, and the model (slow, as drive9) |
| `drive14.py` | the conserved strip on a pasted gene, and the two ways home (slow, as drive9) |
| `drive15.py` | find, composition, codon optimisation, silent sites, excision, export, the walk |
| `drive16.py` | map image export: SVG and PNG, two zoom levels, the plain figure, and that each draws |
| `drive17.py` | a pasted sequence: linear by default, topology as a control, undoing one, the inferred-frame note |
| `drive18.py` | Find hits marked on the map, and that the map's own geometry never re-renders |
| `drive19.py` | three clashing overhangs fixed in one click, and the product left alone |
| `drive20.py` | a fragment taken from a donor file, which is read and never opened |
| `drive21.py` | the walk on both strands, primers already in hand, and that a linear set stays small |
| `drive22.py` | `.dna` export: the real button, the bytes, the primer sites, and Biopython reading them back |
| `drive23.py` | the library: adding, the name rules, surviving a reload, import/export, and that the table fits the pane |
| `drive24.py` | version history: the clock and the name on a revision, the described edit, surviving a reload, restoring a removal, and the file Biopython reads |
| `drive25.py` | two people: two browser contexts, two libraries, one file between them — new work, a later edit winning, a deletion travelling and staying gone, and both machines ending up with the same bytes |
| `drive50.py` | **which colony do I pick?**: a plate of four dropped in at once — the right one named, the broken one called broken, one colony's own evidence on a click, and the way back to a pooled check |
| `drive49.py` | **a comparison somebody can file**: the record downloaded and read — both fingerprints, the rotation and strand recorded as conventions, the changed base in the vendor's own numbering |
| `drive48.py` | **then what did I sequence?**: traces off the wrong tube, traced to the right construct |
| `drive47.py` | **then what is it?**: a mixed-up tube named out of the library |
| `drive46.py` | **is this the same construct?**: rotated, flipped, one base changed, and unrelated |
| `drive45.py` | **a check in the history**: named, verified, recorded, and still there after a reload, with the library's tick |
| `drive44.py` | **restriction cloning**: the donor block opened by hand, a piece chosen, a digest built, and the product checked rather than the row that offered it |
| `drive43.py` | **the peaks behind a difference**: the letters read back out of the drawing and held against the DNA, forward and reverse |
| `drive42.py` | **the record**: downloaded and read as a file — the sequence fingerprint, the unread stretches by position, the standard, and the admission that it is not signed |
| `drive41.py` | **the verdict**: five sets of traces with known faults — partial, clean, a point mutation, a dropped base, a stranger — and the three answers Ori is allowed to give |
| `drive40.py` | **excision with a spare cut**: every digest offered is loaded into the real gel and the promised band checked against it |
| `drive37.py` | **the cursor after a delete**: the cursor at the join, the caret drawn, no wedge, typing into it, Escape, and a delete at the end of a circle |
| `drive38.py` | **codon clicks**: a residue on a forward CDS and on a reverse one, each checked by translating the three bases that got selected |
| `drive39.py` | **the notice bar**: a receipt goes by itself; one reporting a removed feature, or a refusal, waits; dismissing by hand |
| `drive36.py` | **the edited marker**: fresh, edited, saved, undone, a *different* edit at the same history depth, and back at the saved molecule — the third-to-last is the one that used to read as saved and let the work go |
| `drive35.py` | **turning the molecule**: the gene at the front afterwards, length, GC, features and cut counts unchanged, Biopython reading the saved file, undo, and a flip that keeps every protein |
| `drive34.py` | **the menu bar**: every item pressed and checked against the molecule afterwards, items dead only when they should be, one open menu swapped for its neighbour, Escape closing, both Help sheets |
| `drive33.py` | **dragging in the desktop app** (and the reset button, which every gesture there leans on): a plain drag on the DNA still selects, Alt-drag and middle-drag pan from the molecule itself, the distance matches the pointer, and a long drag into the edge keeps even steps, never reverses and comes to rest. Needs `dx build --platform desktop` |
| `drive32.py` | **protein scoring offline**: every outside request refused (release build, then the desktop app); the same catalytic residues come back, every model file from Ori's own origin, nothing outside attempted, nothing cached; and a copy without the model says it isn't installed. Needs the model (`tools/fetch_protein_model.py`) |
| `drive31.py` | **unsaved edits are never replaced without asking**: a sample, the Open button, the library, Restore and Home each asked while edited — refused keeps the construct, its edit and the library; accepted proceeds; an unreadable file never asks; nothing edited never asks |
| `drive30.py` | **desktop Open**: open a file by scripted answer, the notice names its path, Save goes back to that file under its own name (holding the edit), `.dna` lands beside it, a sample forgets the source, Cancel and a non-sequence file are handled |
| `drive29.py` | **closing the desktop window**: nothing edited closes without asking; edited asks; Cancel keeps it open and edited; No closes and writes nothing; Yes saves then closes; Yes with the Save dialog cancelled stays open. `--with biopython --with pywinauto` |
| `drive28.py` | **desktop saves**: every kind of file through `ORI_SAVE_DIR`, read back by Biopython, Pillow and an XML parser; then the real Save dialog via pywinauto — Cancel keeps the edit unsaved, a typed path gets the file. Needs `--with biopython --with pillow --with pywinauto` |
| `drive27.py` | **the desktop app** (`dx build --platform desktop` first): the library, history and author as files, read by Biopython, surviving a hard kill and a relaunch, the previous version in `.bak`, and a damaged library left untouched |
| `drive26.py` | nothing leaves the machine: every request of a full session, against the **release** build it serves itself (`dx build --release --platform web` first), and outside fetch/beacon/image/websocket each refused |

`mkdna.py` beside them builds a SnapGene file, so `drive6.py` and `drive7.py` need no network.
`mkstuck.py` builds `drive10.py`'s fixture: pBR322 with one extra overlapping reading frame
annotated over its only BsaI site, which is what leaves that site with no silent fix. Its header
explains why a plain single CDS essentially never produces one, and
`cargo run -p ori-core --example stuck -- samples/pBR322.gb` is the tool for finding such sites.
`mkorf.py` builds the pastes for `drive13.py` and `drive14.py`: a synthetic gene with one in-frame
BsaI site, and the dead-end one, which it reads out of `STUCK_PASTE` in
`ori-core/src/domesticate.rs` so the browser test and the unit test can't drift apart.

Each run starts a fresh browser profile, so every model test pays the ~37 MB download again:
drive9, 10, 13 and 14 take minutes each. Run them in the background, and don't touch `ori-app`
while they're going (see Gotchas).

The scripts print JSON and don't assert: read the output. Keys that are booleans or that name a
measurement (`cw_vs_text`, `zoom`, `clear`, …) are the ones that are really being checked, so
a value that looks off there is a failure even though the script exited 0.

The tests use the installed Edge (`channel="msedge"`), so no browser download is needed.

The `.dna` reader has one more check, which needs the network but not the browser:

```sh
python tools/snapgene_check.py
```

It downloads files SnapGene itself wrote (the fixtures Biopython uses) and asserts what Ori makes
of them. `drive22.py` covers the other direction with `--with biopython`, and
`cargo run -p ori-core --example todna -- in.gb out.dna` writes one file for checking by hand. The unit tests build their own `.dna` files, so on their own they only prove the reader
agrees with the writer in its own test module. Nothing is vendored into the repo.

Every file Ori writes gets read back by something that isn't Ori — the rule exists because the
first time it was applied it found that **no GenBank file Ori had ever written was readable by
Biopython**. Each is an example that writes the file and a script that reads it:

```sh
cargo run -p ori-core --example lib  -- out.gb samples/*.gb   # a library (inputs after the output)
cargo run -p ori-core --example hist -- out.gb   # a history
cargo run -p ori-core --example team -- out.gb   # a team file, two people, pBR322 and pUC19
uv run --no-project --with biopython python tools/history_check.py out.gb
uv run --no-project --with biopython python tools/team_check.py out.gb
```

`team_check.py` also prints what is no longer in the library but still recoverable from the same
file, which is the claim the history is there to make.
`cargo run -p ori-core --example dump -- file.dna` prints one file the same way, for reading by eye.

The codon usage tables have the same kind of check, also network-only:

```sh
python tools/codon_check.py
```

It re-downloads all eight tables from Kazusa and compares every one of the 64 entries. The unit
tests can only prove a table sums to 1000 and covers every amino acid, which catches a mangled
number but not a plausible wrong one.

Four more of the same kind were added on 2026-11-20, covering the numbers a user acts on that
nothing independent had ever looked at. All four need Biopython and none is in `cargo test`:

```sh
uv run --no-project --with biopython python tools/prot_check.py        # samples/ + tools/refs/
uv run --no-project --with biopython python tools/enzyme_check.py      # add files as arguments
uv run --no-project --with biopython python tools/tm_check.py
uv run --no-project --with biopython python tools/roundtrip_check.py
```

- **`prot_check.py`** (`examples/prot.rs`) compares the protein Ori reads out of every CDS with
  the `/translation` its depositor wrote. That needs the feature's bounds, its strand,
  `/codon_start` and the reverse complement all right at once, and the depositor's answer is
  independent of every one of them — where Ori's own tests translate sequences Ori also built,
  and so only prove `translate` agrees with `CODON_TABLE`. All 13 CDS agree, pBR322's
  reverse-strand `bla` included. It does not fail on two expected differences and names them on
  the line instead: Ori translates the stop codon a CDS contains and `/translation` never shows
  it, and under table 11 a CDS beginning GTG still has M written for it (`lacIq` and `rop` are
  both really GTG).
- **`enzyme_check.py`** (`examples/enz.rs`) compares all 53 enzymes with REBASE — site, both cut
  offsets, every cut position, and the fragment sizes of 5,081 digests over all thirteen files
  (ten circular, three linear, so both branches of `digest`). It reads the offsets out of
  Biopython's `elucidate()` rather than its `fst5`/`fst3`, which are relative to different ends
  and so could be misread the same way a catalogue page can. Everything agrees.
- **`tm_check.py`** (`examples/tmdump.rs`) compares 8,310 windows of 16–30 nt against
  Biopython's `DNA_NN3` + `saltcorr=5`: agreement to 5e-7 °C, so all twelve hand-transcribed
  nearest-neighbour parameters and the salt correction are right. See "Primer Tm" below for the
  convention it had to line up first, and why Ori's is the right one.
- **`roundtrip_check.py`** (`examples/gbout.rs`) parses each file with Biopython, writes it back
  through Ori, parses *that* with Biopython, and compares the two readings — bases, topology,
  and every non-`source` feature by kind, bounds, strand and the name it is known by. All
  thirteen survive, 131 features over the eleven that have any. This is the check whose absence
  let "no GenBank file Ori had ever written was readable by Biopython" happen, and Ori's own
  `pbr322_round_trips` could not have caught it: it reads what Ori wrote with Ori's reader.

**The one disagreement any of them found is Biopython's, not Ori's.** Its `catalyse` cuts pUC19
with BsmBI into 2,728 bases and an empty fragment, for a 2,686 bp plasmid — 2,686 plus the 42 bp
piece counted twice. Its own `search` puts the cuts at 3 and 45, which is exactly the 42 and
2,644 Ori reports, so the bug is in `catalyse` for a type IIS site whose cut falls across the
origin. `enzyme_check.py` notices the pieces do not sum to the plasmid, says Biopython disagreed
with itself, and compares against its cut positions instead. Two things to take from it: the
origin is where this class of bug lives, and the better-established tool is the one that had it.

## Does this primer fold, or pair with itself? (`thermo.rs`, `fold.rs`, 2026-11-20/22)

A primer with a stable hairpin over its 3′ end cannot be extended, and nothing in its melting
temperature says so. Nor does anything say that two copies of it will pair with each other and
copy each other into primer-dimer. Ori computes both, and **both are now in the app** (2026-11-22,
`b5c4dee`): the primer you paste into Primer check, the two primers Design PCR primers hands
back, and every primer in a sequencing walk.

### The licence, which is the first thing to know

Primer3's `thal` does exactly this job, and `primer3-py` puts its source and its full parameter
files on this machine. **It is GPL-2.0.** Building on it would oblige Ori to hand its source to
everyone it is sold to — the same class of decision as auto-annotation, and bigger. Its algorithm
has not been read; only its licence header. It is the **oracle only**: `tools/oligo_check.py`
asks it the same questions and compares, which is testing against a program rather than building
on one, and nothing of it ships. Keep it that way.

The parameters come from two places that are fine to use:

- **Biopython** (permissive licence) for 51 internal mismatches, 32 dangling ends and 48 terminal
  mismatches — measured by Allawi & SantaLucia and Bommarito et al.
- **SantaLucia & Hicks (2004)**, Annu. Rev. Biophys. Biomol. Struct. 33:415–440, Table 4 and the
  equations around it, for the loop penalties, the Jacobson–Stockmayer extrapolation, the
  0.3 kcal/mol asymmetry penalty and the 0.5 kcal/mol closing AT penalty. The PDF is readable;
  `pypdf` gets Table 4 out as text, and pages 14–15 hold the equations.

`ori-core/src/thermo_table.rs` is **generated** by `tools/gen_thermo.py` — do not hand-edit.

### The rule the whole thing is built under

**Ori never tells anybody a primer is clean.** It reports folds it finds and says nothing
otherwise. That is what makes the residual miss rate affordable: a miss costs silence, not a
wrong answer. Nothing built on this may turn that silence into "this primer is fine".

### What it agrees with, measured

`tools/oligo_check.py` folds 6,641 primers from the samples and refs and compares each with
Primer3. **No hot hairpin is missed entirely.** Where both find a fold (4,098), Ori reads
+4.8 °C of Primer3 at the median and 82% agree within 10 °C.

### The threshold, and the measurement that was missing from it (2026-11-22)

`WORTH_WARNING_C` was 45 °C, taken off the sweep the check prints: the lowest threshold at which
no everyday primer is flagged, because at 40 °C the lacZ reverse primer is and Primer3 finds no
hairpin in it. **That sweep was over the wrong population.** The 6,641 oligos are sliced out of
the plasmids at a fixed stride, and nobody orders those. The primers people see are the ones Ori
designs, and the new `designdump` example prints all 385 of them — every walk and PCR design over
every sample — with the raw temperature of the worst fold in each. **45 °C put a fold note on 59%
of them.** Three notes in five is decoration, and decoration is read past: the same failure as a
screen that cries wolf, reached from the other end.

So there are now two thresholds, because there are two questions:

| | fold anywhere | fold over the 3′ end |
|---|---|---|
| what it costs | some of the primer, so some yield | the primer does not work at all |
| threshold | `WORTH_WARNING_C` **50 °C** | `OVER_THREE_PRIME_WARNING_C` **45 °C** |

Splitting them is what makes the raise affordable. Over the 385 designed primers it takes the note
rate from 59% to 33% and **keeps every one of the 35 folds that sit over a 3′ end**; letting the
3′-end case follow the other one up to 50 °C would buy 33% → 30% by throwing away 11 of those 35,
a third of the only kind of fold that decides whether a primer works. Against Primer3 the mild
threshold now stays quiet on 30% of its hot hairpins rather than 12%, and the false-alarm rate
falls with it from 4.9% to 1.7%. `oligo_check.py` guards the miss rate at **45 °C**, not at 50 —
the 30% is a decision, and a test that fails on it would be testing the decision rather than
watching for a regression.

**It does not fix the pBR322 walk, and that is the finding.** Seven of its twelve primers carried
a note at 45 °C and seven still do, because their folds are at 57, 59, 59, 61, 61 and 69 °C —
genuinely warm, not borderline. A 21-mer chosen for a 60 °C Tm out of a GC-rich plasmid folds, and
saying so is correct. What an absolute threshold cannot say is the thing that would settle it: a
fold at 59 °C matters in a primer annealing at 60 °C and is irrelevant in one annealing at 72 °C.
**The right comparison is the fold's Tm against the primer's own annealing temperature, not
against a constant.** It needs no new parameter, which was the first thing assumed wrong about it:
both numbers come out of the sequence `concerns` is already handed, `primer::tm` for one and the
fold search for the other. So it was measured instead of argued about — `designdump` now prints
the primer's own Tm beside the fold's:

| mild fold reported when | notes on the 385 designs | folds over a 3′ end kept |
|---|---|---|
| ≥ 50 °C (shipped) | 127 (33%) | 35 of 35 |
| ≥ the primer's own Tm | 72 (19%) | 35 of 35 |
| ≥ own Tm − 5 | 98 (25%) | 35 of 35 |
| ≥ own Tm − 10 | 131 (34%) | 35 of 35 |

On pBR322's walk the relative rule is the difference between seven notes and three, and the three
it keeps are the folds at 61.7, 61.4 and 69.4 °C — each one *above* the Tm of the primer carrying
it, which is the case where the primer is more interested in itself than in the template.

Two things the measurement says that are worth having before anyone picks this up:

- **It barely matters for Ori's own designs**, and not for the reason it looks like. Every design
  targets 60 °C, so the 385 primers span only 50.9–62.2 °C with a median of 60.0 — against that
  population "the primer's own Tm" *is* an absolute threshold near 60 °C. Where the relative rule
  earns its keep is the primer somebody **pastes into Primer check**, which Ori did not design and
  which may anneal anywhere.
- **The margin is the whole decision, and there is no oracle for it.** Primer3 does not model an
  annealing temperature either, so nothing here can be compared against anything: at own Tm − 5 a
  fold at 65 °C in a 75 °C assembly primer with its tail goes quiet, and whether that is right is
  a judgement about the bench and not a number this measurement can produce. That is why the rule
  is sitting here measured and unbuilt rather than shipped at a guessed margin.

`tools/thermo_check.py` is the other half: 2,475 duplexes, 2,430 holding a single internal
mismatch, all agreeing with Biopython to 5e-5 °C.

### Five things the measurement decided, every one of which I had wrong first

1. **A perfect-stem model is not good enough.** The first attempt only found runs where every
   base pairs. It missed **1,287 of the 3,004** primers Primer3 finds a hairpin in, and wrongly
   flagged two everyday primers. It was thrown away rather than shipped, which is the whole
   reason the measurement is written before the feature.
2. **A structure with unfavourable free energy is still a structure.** Refusing ΔG°37 ≥ 0 threw
   away 641 hairpins Primer3 puts above 40 °C. Primer3 reports one at ΔG +0.19 melting at 35 °C.
3. **The search still minimises ΔG, not Tm.** Choosing by melting temperature put a fold at
   **35,000 °C** at the top, because Tm is ΔH/ΔS and entropy can come out near zero.
4. **A loop of three gets the terminal stack**, departing from Equation 8 where it starts at
   four. For CCCATGAAGACGGTACGC that is the difference between 68 °C and 2 °C on the same stem.
5. **The bases flanking the outermost pair are one terminal stack, not two dangling ends.**
   Separately they over-rate the helix end by ~5 °C and flag everyday primers.

And one that is worth remembering generally: **a hairpin melts by `ΔH × 1000 / ΔS − 273.15`**
(Equation 11), with no concentration term, because nothing has to find a partner.
`primer::tm` is the two-strand equation and using it for a hairpin is not a small error.

### The self-dimer (`fold::self_dimer`, `575c51b`, 2026-11-22)

Two copies of one primer annealing to each other. Worse than a fold: both copies are consumed,
and if a 3′ end is inside the duplex each copy is a *template* for the other, so the short
product they make amplifies on its own for the rest of the run. `tools/dimer_check.py` is the
oracle check, Primer3's `calc_homodimer` the oracle, under the same licence rule as above.

The measurement threw away the first model and corrected the second, which is the pattern now:

1. **One contiguous duplex is not enough** — it stayed quiet on **75%** of the dimers Primer3
   puts above 40 °C. A hot dimer is rarely one helix: `GCCCCGTGGCCGGGGGAC` dimerises as four
   separate four-base helices with a base or two unpaired between them, and reading it as its
   best single helix put it at 2 °C against Primer3's 41 °C. So it is a chain of helices with
   bulges and internal loops, through the same loop rules the hairpin uses. Those now live once,
   in `junction`, stated in **bases rather than positions** — a hairpin's partner runs back down
   one array and a dimer's runs along another, so positions were the only thing they could not
   share.
2. **The ends were missing their dangling bases**, which put every dimer ~14 °C below Primer3.
   Same correction the hairpin needed: with a base on both strands they are one terminal stack,
   not two dangles.
3. **An internal loop of one against one, where the two facing bases can pair, is not a loop** —
   it is a base pair, priced identically, so the search had two descriptions of one molecule and
   reported whichever it reached first. It reported the one pairing fewer bases: a perfect
   16-base duplex came out as eleven pairs with five "mismatches", every one of them
   Watson–Crick. **The energy was right the whole time and only the drawing was wrong** — a bug
   no test on the number could see, and the reason `the_pairs_run_opposite_ways_and_are_all_real`
   and `a_dimer_can_be_a_chain_of_helices_with_loops_between` check the structure and not the Tm.

After those: nothing Primer3 calls hot is missed entirely, nothing read more than 15 °C colder,
and where both find a dimer Ori reads **−1.7 °C** of Primer3 at the median with 80% inside 10 °C.

`DIMER_WORTH_WARNING_C` is **35 °C**, measured not picked. The rule that set the hairpin
threshold does not settle this one — *no* everyday primer is flagged at any threshold down to
30 °C — so the tie-break is the false-alarm rate: 35 °C stays quiet on 6% of Primer3's hot dimers
(against the 12% accepted for hairpins) and speaks up on 0.6% of arbitrary primers, where 30 °C
buys that last 6% for six times the noise.

### In the app (`b5c4dee`, `drive52.py`)

`fold::concerns` is the only place the two thresholds are applied, so no caller can turn silence
into "this primer is fine". It returns **sentences, not temperatures**: "still annealed at 68 °C"
tells somebody who already knows what that implies, and leaves out that each copy is then a
template for the other. Worst first, each `Line` marked `serious` (something that stops the
polymerase or copies the wrong thing) or not (something that costs yield).

- `StructureNotes` renders **nothing at all** when there is nothing to say. There is deliberately
  no "looks fine" state to draw, and `drive52.py` checks there is not even an empty box.
- The walk's block heading separates the two kinds — "4 of these fold or pair with themselves ·
  none over a 3′ end" — because four cold folds and four that cannot start are the same count and
  a different morning.
- Printing the sentences found one that would not be believed: "2 bp stem, still folded at 50 °C"
  reads as a slip. It is the model's real answer (two pairs round a three-base loop, the case the
  triloop terminal stack was added for), so the sentence now carries the loop and the number has
  something to stand on. **Print the English before shipping it** — that is the third time doing
  so has found something.
- The notes are a list, not a table, and the row flag went *inside* the name cell: `drive15.py`
  and `drive21.py` reach the walk by `table.list` **last** and read a row's **last cell**. Adding
  a table after it, or a column after Reads, would have broken both silently.

### The pair, which is a different question (`cross_dimer`, `94ada99`, 2026-11-22)

A PCR pair is most often killed by the two primers annealing to *each other*, and neither
primer's own `concerns` can see it: it is a property of the tube, not of a primer. It shows
between the two cards in Design PCR primers, where it belongs to neither.

`dimer_at(a, b)` is the whole of it — `self_dimer` is the case where `b` is `a`, and nothing in
the recursion knew the two were the same molecule. What did have to change was everything
assuming one length: the table is rectangular, each strand is asked about its own 3′ end, and
`flank` reads each one's own end rather than the first's.

`tools/pair_check.py` measures **two populations, and the reason is the point**:

- **166 pairs Ori really designs**, across every sample plasmid. Primer3 finds a cross-dimer
  above 40 °C in *none of them*. That is a real finding — choosing a primer already selects
  against the sequences that do this — and it also means a check measured only on those cannot
  fail, which is not a check.
- so the range is exercised on **2,000 pairings of arbitrary oligos** out of the same plasmids,
  which nobody would run. 21 are hot, none missed entirely, median **−2.2 °C** of Primer3 with
  83% inside 10 °C. At 35 °C: 14% quiet, 0.2% false alarms. **The self-dimer's threshold holds
  for pairs**, which is what the measurement was for.

On the real pairs Ori reads −3.3 °C of Primer3 at the median, and the textbook primer-dimer —
two primers whose 3′ ends are complements — comes out at 53.6 °C against Primer3's 54.8.

**It refuses to ask this of a sequencing walk.** Those primers each go in a tube of their own and
never meet, so a cross-dimer between two of them means nothing and reporting one would be
inventing a problem.

`drive52.py` drives it through the real UI rather than asserting it in a unit test: no sample
region gives a hot pair (that is what `pair_check.py` found), so it **builds a molecule that
must** — the same GC-rich motif at both inner ends of the region, which makes the forward and
reverse primers near-perfect complements. Note the region has to be `1..len-1`: bare pasted bases
load *linear*, and `1..len` there is the region that wraps right round, which is empty.

### The walk picks around them (`cccacec`, 2026-11-22)

`sequencing::pick` already walked a 90-base window backwards from the ideal position and took
the first primer whose Tm was close enough. It now **passes over one whose own 3′ end is held
down** and takes the next that is not. The window was already being walked, so it costs only the
structure search.

**A preference, never a filter.** If everything in the window is held down the best one is still
returned: an unread stretch is a worse answer than a primer that might work, and Ori does not
claim the ones it returns are clean either way. For the same reason a right-temperature primer
with a held-down 3′ end still beats a wrong-temperature one — the fold is a risk and the
temperature is a certainty.

The test plants the trap at exactly the position `pick` looks at first and proves it twice: that
the primer growing from *that* position is good enough to have been chosen and is held down, and
that the one returned instead is not and still covers the base it had to reach. The guard against
this becoming a filter is `a_real_walk_hands_over_nothing_that_cannot_start`, which also asserts
pBR322 is still read end to end.

### What is left
- Known gaps in the model, all of which make Ori read a structure as *less* stable than it is:
  **multibranch loops**, the **triloop/tetraloop bonus tables** (supplementary material the paper
  does not carry), and, for dimers, any pairing *within* a copy while the two are annealed. The
  checks measure the miss rate rather than assuming them harmless.

## What will this PCR make? (`pcr.rs`, 2026-11-23)

Two primers and a template is the most ordinary thing anybody does with a plasmid, and the two
questions that follow are always the same: **what size band should I see**, and — on the day it
goes wrong — **why did I get two bands, or none**. Ori could already design a pair for a region
(`primer::design_pcr`) and say whether a primer folds or dimerises (`fold`). Neither answers the
question above, because both are about the primers and this one is about the **template**: a
primer binds where the template lets it, not where it was designed to.

`pcr::amplify` takes the primers somebody already has, finds every place each one anneals on
either strand (through `primer::find_annealed_sites`, so a tailed primer anneals by its 3′ end
like a real one), and reports every product the set would make. One product is the answer
somebody wanted. Two is the answer they needed.

### The threshold that cannot exist, and the measurement that proved it

The first design had a constant: a site primes if the stretch that is really annealed melts above
`PRIMES_AT`, which looked obvious at 50 °C — a routine anneal is 55–60 °C, so a stretch that has
melted by 50 is not being extended. Two measurements killed it.

- The **M13 reverse primer**, which half the plasmids in the world are checked with, has only
  **46 °C** of annealed stretch on pUC19. At 50 °C Ori called everybody's first PCR faint.
- Sweeping every exact stretch of pBR322 by length: ten-base stretches reach **49 °C** when they
  are GC-rich, and twenty-base stretches drop to **37 °C** when they are not. The two populations
  — "a real primer site" and "a short accidental match" — overlap completely.

So no constant on the site alone can be right, because what decides it is not a property of the
site: it is **the annealing temperature the reaction is run at**, which is the user's to set and
Ori's to be told. `amplify` therefore takes it, and every verdict is stated *at* a temperature.

`usual_anneal` guesses the one a person would have set: the coolest primer's Tm less `MARGIN_C`
(5 °C), off the *whole* primer, because that is the number read off an order sheet when the
programme is written. Its consequence is the point — **the pair you ordered always primes at the
temperature it returns, by construction** — so every extra band Ori reports is a band from a site
nobody designed, never your own pair being second-guessed. Products within `MARGIN_C` below the
anneal are kept separately in `Pcr::faint`, which is the touchdown-or-gradient answer: the band
that appears only on those runs is exactly the band somebody is trying to account for.

What specificity actually comes from, measured the same way: at 20 °C the M13 pair on pUC19 gives
**no extra bands at all**, because those two 17-mers have no other exact ten-base 3′ match
anywhere on the plasmid. `MIN_ANNEAL` is doing the specificity and the temperature is deciding
which found sites fire — two mechanisms, two jobs, and
`the_annealing_temperature_decides_what_is_a_band` says so rather than leaving it to be assumed.

### The guard is a measurement, not an opinion

`a_designed_pair_is_never_reported_as_two_bands` designs 48 pairs across both sample plasmids and
requires each to give **exactly one band and no marginal ones**. The count is asserted exactly, so
the first false band fails it. A tool that cries "two bands!" at a clean pair gets turned off, and
then the one time it was right nobody is listening.

### What it refuses to do

- **Judge the primers.** Folding and dimerising stay in `fold`, which the Primers tab already
  asks. The two halves of "why is the lane empty" are deliberately computed by different modules:
  a template with perfect sites still gives an empty lane if the two primers prefer each other.
- **Promise a band.** Yield depends on the enzyme, the programme and the template amount, none of
  which Ori knows. What it can say is which products *can* form and which out-competes the rest —
  `Pcr::favoured`, the shortest, which is a consequence of how PCR works rather than a guess at
  yield. Every cycle copies the short product in the time the long one needs part of a pass, so a
  second band that is *smaller* than the intended one is worse news than a larger one.
- **Pretend a long product is a product.** Past `MAX_PRODUCT` (10 kb — a property of an afternoon,
  not of DNA) a pairing is reported as the distance it is: "the primers face each other, but
  11.6 kb apart" is the answer when somebody has aimed two primers the wrong way round a circle.

### Topology, again

`Nothing::FacingAway` can only happen on a **linear** molecule. On a circle two opposed primers
always face each other one way round, so the failure is a distance rather than a direction — and
the same two primers that make nothing on a line make 1.9 kb of pBR322 through the origin.
`facing_away_only_happens_on_a_linear_molecule` asserts both halves, because the difference
between them is the whole of what topology means to a PCR.

### Reading the sentences found four bugs no assertion about numbers would have

The rule from [ori-verify-the-artifact] again, and it earned its keep: with every biological test
passing, the output read

- `1001 to 1000` for a product that goes right round the molecule (a site-directed mutagenesis —
  the ordinary case, printed as if it were a mistake);
- a product through the origin that did not say it wrapped;
- `(17 and 17 bases of primer annealed)` recited about a primer that is *entirely* annealed,
  because the clause fired on length alone rather than on there being a tail at all;
- and the two-band case, whose two product lines both read "tetF forwards, tetR back" — identical,
  with the fact that mattered (one primer annealing twice) in neither. `Pcr::doubles` now names it
  and where: "tetF anneals at 2 places: 1001 forward and 2401 forward."

`reads_as_english` asserts those sentences whole, so the wording cannot rot quietly.

### In the app (`drive53.py`)

The section sits in the Primers tab **below** Design PCR primers rather than inside it, because
the primers being checked are usually not the ones Ori just designed — they are the ones in the
freezer, and the question is being asked because a gel came out wrong. "Check the pair above"
bridges the two in one click.

Two things on screen are load-bearing and both were added after reading the output:

- **the annealing temperature is an input**, pre-filled with `usual_anneal` so the common case
  needs no thought, with a button back to it after a change;
- **the site count is shown even when there is no product**, because "no product" and "this primer
  is for another plasmid" are different problems and that number is what tells them apart.

`drive53.py` checks the half no unit test can: that the question can be asked from the screen,
that the temperature really is the control in both directions (75 °C loses the band and says which
anneal would bring it back; the button restores it), and that **Copy product** puts the real
product on the clipboard — read back out of it and compared against the molecule, not merely
counted. Two of its assertions were wrong at first in the same way and are worth remembering:
`ul.structure-notes` and `p.stats` are rendered by the *design* card too, so the new ones carry
`pcr-notes` and `pcr-stats`; and the wrong-plasmid case first put M13 forward in box 1 against
pBR322, which does not bind either, so it passed for the wrong reason.

## Which digest tells these apart? (`screen.rs`, 2026-11-23)

Every editor shows the digest of one plasmid. The decision in front of somebody is a comparison
across several — two constructs differing by a swapped promoter, or the one on screen against the
other one on the bench — and it is taken with a catalogue and a guess: **which enzyme do I put in
the tube so that one gel answers the question.**

`screen::tell_apart` walks the 249 distinct cut behaviours and ranks the ones whose lanes a gel
could be read apart. It lives in the Library tab, under "Tell apart", because that is where
several constructs are; every other panel in Ori is about the one on screen.

### A gel is not a list of numbers

The naive version is to digest everything and keep the enzymes whose fragment lists differ, and it
is wrong in the way that matters. 4.0 kb and 4.3 kb are different numbers and the same band. 180 bp
is a number and not a band at all. So the judgement runs through the same `digest::migration`
curve the gel on screen is drawn with:

- a fragment is a **band** only inside `SMALLEST`..`LARGEST` (250 bp to 20 kb); outside it,
  everything piles up at one end of the gel where nothing is resolved;
- two bands are **two** bands only if they run `RESOLVES` apart — 4% of the gel, which on the
  log-scale migration curve is a factor of 1.19 in size. At 1 kb that is 200 bp; at 5 kb it is a
  whole kilobase. The second figure is the one the list-of-sizes answer gets wrong every time;
- and a **doublet is one band**, because two fragments of nearly the same size are read as one
  brighter band. Otherwise "the band counts differ" becomes a difference nobody can see, which is
  the same mistake one level in.

### Three things the ranking says, all of which I had the wrong way round first

1. **An uncut lane is the last answer, not the first.** Cut against not cut is the most obvious
   difference a gel can show, and it was ranked top to begin with for exactly that reason. It is
   also precisely what a dead enzyme, a wrong buffer or a forgotten tube looks like. Two lanes
   that both plainly digested carry their own evidence that the reaction worked; an empty lane
   carries none. It is still offered when nothing better exists — with the caveat in the sentence
   (*"run a lane you know cuts beside it"*), not in a comment.
2. **A band count beats a shifted band**, because counting bands does not depend on reading a
   ladder, and so survives a gel that ran badly.
3. **Crowding counts the fragments nobody can see.** An 18-cut digest of pBR322 shows three bands
   and fifteen fragments piled at the bottom. Judged on its visible bands alone it ranked as the
   cleanest answer available; on the bench it is a smear with three bands over it. `crowding()`
   counts bands *plus* hidden fragments.

The payoff is visible in the answers: for pBR322 against pUC19 the top answer went from "Acc65I —
it cuts one and not the other" to "AccI — 2.8 kb and 1.6 kb against 2.7 kb", which is a gel that
proves it ran.

### What it refuses to do

- **Suggest a double digest.** 249 behaviours are some 31,000 pairs, each needing a digest of
  every construct, and a single enzyme nearly always exists — 178 of them separate pBR322 from
  pUC19. If none does, that is said rather than worked around.
- **Rank a partial answer above a complete one.** With three constructs, "tells A from B" is not
  an answer to "tell these apart", and offering it first invites somebody to run it and believe
  the result. Partial answers are kept, last, and labelled with the pairs they leave together.
- **Pretend it can separate identical molecules.** Two constructs that are the same sequence — or
  the same sequence written from another start point, which `compare` already recognises — have
  the same gel under every enzyme. That is reported as `Screen::same`, because "no enzyme
  distinguishes them" invites a hunt for one.
- **Say what a gel will measure.** The sizes are what the digest gives.

`Screen::examined` exists for one distinction that was otherwise impossible: with every list
empty, "nothing distinguishes these" and "nothing was asked" are the same value, and the first
deserves a sentence while the second deserves silence.

### Reading it found the two bugs

As with `pcr.rs` the same day, the bugs were in the output rather than in the arithmetic. A merged
doublet was reported under `hidden`, so a lane claimed a fragment "too small to see" that was
1,240 bases long **and the band sizes no longer added up to the plasmid**. Bands now carry how
many fragments run in them, print "(a doublet)", and `a_doublet_is_one_band_and_says_so` asserts
the arithmetic closes to within the slack a doublet implies. The other was the uncut-lane ranking
above, which only looked wrong once the recommendation was read as a sentence.

### …or with a PCR (`screen::by_pcr`, 2026-11-23)

The commonest screen in the building, and a different question from the one above: not *which
enzyme should I choose* — the primers are already decided, usually a stock pair out of the
freezer — but **what will each candidate give, and will I be able to tell them apart when it
does.**

An insert-bearing construct at 1.2 kb against an empty vector at 322 bp is a screen worth running.
The same two at 322 and 382 bp is a morning spent proving nothing, and the only honest moment to
learn that is before the plate goes in. `by_pcr` says which it is.

It reuses this module's gel entirely — `Band`, `Lane`, `RESOLVES`, the doublet merge, the
invisible fragments — because a PCR product on an agarose gel is read by exactly the same eye as a
digest fragment, and `compare_lanes` therefore needed no change at all. What it does not reuse is
`Choice`: there is no enzyme to choose, so the answer is one set of lanes and a verdict about them.
The one real difference is that **no product is an empty lane rather than a band**, where an uncut
digest is a band in the wrong place.

And the empty lane carries the same caveat as the uncut one, which matters more here: *"reading
empty by an empty lane is reading it by the thing a failed PCR also looks like."* "No band means
the insert is absent" is how colony screens are actually read, and a PCR fails for a dozen
ordinary reasons a digest does not. So it says so, and says what to do — run a pair you know
amplifies on the same colony, or pick primers that give both a band.

In the Library tab it is a folded-away form under the digest button, because choosing an enzyme is
the answer Ori can work out on its own while this one needs primers somebody has to fetch. Asking
either question puts the other answer away: two verdicts on screen, one about a digest and one
about a PCR, is two answers to one question, and `drive54.py` counts the verdicts to keep it so.

One thing a test caught about writing tests: the arithmetic filler used for a made-up 900-base
insert (`b"ACGT"[(i * 11 + i / 3 + i % 7) % 4]`) **repeats every eighty-odd bases**, which planted
a second priming site and gave the lane a second product. A made-up sequence is still a sequence,
and this module reads sequences — the inserts are generated by an LCG now. `Lane::bands` is also
documented as largest-first, the way a gel is read top-down, since `bands[0]` being the *biggest*
band is a trap a test fell into.

### In the app (`drive54.py`)

Tick two or more constructs and press the button; it is computed on a press rather than on every
render, since a few hundred digests plus a comparison per pair is not a per-keystroke cost. The
answer carries a line per construct, up to four alternatives, and a button that loads the named
enzyme into the Digest tab.

That last button is what `drive54.py` is really for: **the gel it points at has to be the gel you
get**. The check reads the band numbers drawn beside the gel's own bands — `text.gel-size`, the
artifact — and compares them with the sizes the answer promised for that construct. It also pins
that the answer dies when a construct is unticked or the tab is switched, so a gel can never be
shown for a set nobody asked about (the panel-state mistake NOTES.md already records twice).

Two things the check could not do from the UI, both worth knowing:

- **Two identical constructs cannot be added by button.** Adding the one on screen twice is
  recognised as the same construct, which is right. So the twin goes in as a *file* — written out
  of `samples/pBR322.gb` as a FASTA under another name — which is also how it really happens:
  somebody is sent a construct they already have.
- The library renames to what a GenBank LOCUS line can hold, so pBR322 is in there as
  `SYNPBR322`. The script asserted the pretty names at first and failed for a reason that had
  nothing to do with what it was checking; it now reads the names out of the library.

## Will a vendor make this as written? (`synthesis.rs`, 2026-11-23)

The step after codon optimisation, and the one that costs a week. You design a construct, paste it
into an ordering form, and three days later it comes back as "complex sequence — requires review",
or quietly as a quote for twice the price and twice the time. What tripped it is almost always one
of four things, every one of them visible in the sequence before it was ever sent:

- **a window of extreme GC** — and the window is the point: a sequence can sit at a comfortable
  50% overall while a hundred bases inside it are at 85%, and it is the window a vendor reads.
  The same hundred bases are what a polymerase will fight afterwards, so it is worth knowing
  whoever makes it;
- **a long homopolymer**, which every polymerase in the process slips on, and the limit for G and
  C is lower than for A and T;
- **a long direct repeat**, which is where an assembly recombines — and a vendor assembling from
  oligos cares about this more than anybody;
- **a base that is not a base.** An `N` cannot be synthesised at all: somebody has to decide what
  it is first. That outranks everything else and is the one verdict with no threshold behind it.

### The limits are the user's, and the verdict says so

This module cannot tell you a vendor will accept a sequence, and does not try. Limits differ
between suppliers, move between their service tiers and change without notice, so they are
**inputs with typical defaults** — the same shape as the annealing temperature in `pcr.rs`, a
control you set from the quote in front of you rather than a number Ori pretends to know. No
vendor is named anywhere in the module, because a named vendor's numbers would be stale before
anybody read them.

The verdict prints the numbers it applied: *"4 things here would be reviewed by a vendor working
to 45–55% GC, runs of 10/6 and repeats under 10 bases."* An answer that hid them would be claiming
an authority this has no right to, and the panel shows the same limits as editable boxes for the
same reason — a setting that the user cannot see is not a setting.

It also **does not rewrite anything**. Flattening a GC window by changing codons is `optimize`'s
and `silent`'s business; doing it here would be editing somebody's gene because a threshold they
did not choose said so.

### Reporting it as a person would read it

Three rules, each of which exists because the obvious version is unreadable:

1. **A 300-base rich stretch is one span, not 250 overlapping windows**, and a 60-base repeat is
   one repeat, not the forty 20-base ones inside it.
2. **Rich and poor are never merged into each other.** A sequence can fall from too rich to too
   poor with no acceptable window between, and one span covering both describes neither — the fix
   for each is the opposite of the fix for the other.
3. **Spans tile; they never cover the same base twice.** Windows overlap by nature, so a GC-rich
   gene with one poorer dip came back as 6–663 rich, 625–675 poor and 650–1191 rich: three spans,
   two of them describing some of the same bases, reading like three problems where there is one
   region and a dip. Each base now belongs to the first window that complained about it. And a
   tiled span shorter than one window is dropped, because nothing shorter than a window was ever
   measured — *"664 to 675 is 42% GC over 12 bases"* claims something about twelve bases that no
   measurement was made about.

That last one was found by reading the real output for `tet` in a browser. No count was wrong; the
numbers were all correct and the three sentences together said something false.

### What it says about real molecules

One line each, which is the test of whether it is worth having. pBR322 and pUC19 are both queried
on **exactly the same 63 bases** — the AT-rich unwinding element of the pMB1 origin they share, at
21% GC. The two spans are byte-for-byte identical, which is the evidence that what is being found
is that element rather than a threshold firing on noise: a check that picked a different stretch
in each would be measuring nothing in particular. And `tet`, a real 1,191-base gene, comes back
with nothing to say at all, which is the other half of the claim — a check that complains about
ordinary sequence is one nobody reads twice.

Both test fixtures are generated by an LCG rather than cycled from a motif. The first draft cycled
a 50-base string, which is a direct repeat every fifty bases: the filler was the very thing the
module exists to find, and four tests failed on their own scaffolding. The same trap caught
`screen.rs`'s fixtures, and it is worth stating as a rule — **a made-up sequence is still a
sequence, and these modules read sequences.**

### In the app (`drive56.py`)

Under the selection in the details pane, because the thing somebody orders is a stretch they have
selected: an insert, a gene, a whole construct. Silent under 100 bases — nobody orders eighty
bases from a synthesis company, and that is what the oligo panel above it is for.

Each line selects the bases it names, so "10 bases at 705 are repeated exactly at 819" is one
click away from being on screen. `drive56.py` checks that by parsing the length out of the
sentence and comparing it with the base counts the details pane then shows for the selection —
the artifact, not the markup. It also tightens the repeat limit to an absurd 10 bases and narrows
the GC range to 45–55% to prove the limits really are a control and not decoration, since a
setting nobody can move is a decoration.

**And it broke an older check, which is what the full suite is for.** The ordering card is a
`div.verdict` in the details pane, and `drive53.py` read `document.querySelector('.verdict')` to
find the *PCR* verdict on the other side of the screen. From the moment this panel existed, the
first `.verdict` in the DOM was the ordering one, and drive53 failed with four complaints about a
sentence that had nothing to do with PCR. Nothing in the PCR feature had changed.

The fix is the one `pcr-notes` and `pcr-stats` already exist for: the card carries `pcr-verdict`
as well, and the check reads that. The lesson is older than either — **a check that reaches across
the whole page for a generic class is a check that will be broken by the next card somebody adds**
— and so is the reason it was caught at all: the suite is run end to end, not script by script.


**And with nothing selected it checks the whole molecule**, in the "This molecule" card, folded
away. Two reasons for it being there at all, one of them a gap this found: a whole construct is a
thing people order — plasmid synthesis is a service now — and **there is no way to select a whole
molecule.** Ctrl+A does nothing, which `drive56.py` discovered while trying to use it to get a big
selection. Rather than invent a select-all, the check sits where whole-molecule facts already
live, beside the GC extremes.

That is also the most convincing thing in the panel, because it is the real-data case: open
pBR322, open the fold, and the one line is *"3221 to 3283 is 21% GC over 63 bases — too poor for
standard synthesis"*. Click it and the details pane reports A 27, C 6, G 7, T 23 — thirteen GC in
sixty-three bases, which is the origin's unwinding element and the number the line claimed, read
back out of the UI rather than out of the module.

### The fold is not a matter of taste: an always-on card cancelled a click

It was not folded at first, and that broke `drive14.py` in a way worth writing down, because the
fragility it exposed is Ori's own rather than this card's.

The card added some 275 px to the **"nothing is selected"** state of the details pane and nothing
at all to the selection state. So clicking a base swapped a tall card for a short one, the page
shrank under the pointer between `mousedown` and `mouseup`, and the `mouseup` landed on the
backdrop whose job is to clear selections. The base selected itself and then unselected itself,
and the check failed looking for an Edit button that never appeared. Nothing in the sequence view
had changed.

Two things were ruled out before that was understood, both by probing rather than by reasoning:
the click really did land on the right `.dna` element (`elementFromPoint` said so), and scroll
depth was not the cause — pBR322 scrolls *further* (375 px against 343) and clicks fine. What was
left was the height difference between the two states of one pane.

**A layout shift between those two states can cancel a click.** That is worth knowing on its own.
The fix here is simply not to provoke it: opening the fold, rather than loading a molecule, is
what makes the pane taller.

### Three page-wide selectors, one lesson

Adding one card to a shared pane broke fourteen browser checks, each in the same shape — a
selector that reaches across the whole page and now finds something new:

- **`.verdict`** — twelve scripts. That class means *the* answer to the question somebody just
  asked, and they all read it on that understanding. The ordering card borrows the look (the CSS
  rules name both) and keeps its own `order-verdict`, which is also right for a reader: a
  permanent verdict competes with every real one for the eye.
- **`.form-row input[type="number"]`** — `drive52.py`, filling a primer region's start and end,
  started counting the ordering limits' boxes. Scoped to `.panel`.
- **`.order-fold summary`** — mine, written the same afternoon as the warning about this, matching
  the nested "Limits" summary as well. `> summary`.

And one browser detail: inside a closed `<details>`, this card still reports an `offsetParent` and
a 42 px `getClientRects()` entry. "Is it in the DOM" and "is it shown" are different questions and
only `checkVisibility()` answers the second — which is what `drive56.py` asserts the fold with.


## The product keeps the vector's annotations (`ligate.rs`, 2026-11-23)

Found while wiring `fusion` into the place it is worth most. A cloning product is a plasmid
somebody has to work with afterwards, and this one was **a nameless circle**: pBR322 went in with
bla, tet, its origin and forty-odd other features annotated, and the product came out with one
`misc_feature` for the insert and nothing else. Every later question about the construct — which
genes are on it, is the tag in frame, what does a digest of it look like — was unanswerable, and
nothing said why.

Gibson and Golden Gate had carried features through since they were written (`Fragment` holds
them, `features_move_with_their_fragment` pins it). Restriction cloning never had, which is the
one thing about this that is simply an omission rather than a judgement.

A `Piece` now carries the annotations of the molecule it was cut out of, on its own top strand,
clipped at the cuts by the same `clip` that `assembly::Fragment::from_region` uses — made
`pub(crate)` rather than copied, since a feature clipped into a fragment is the same arithmetic
whichever module asked, and two copies of it are two chances to get the wrapped placement wrong.

### Turning a piece over is not just reversing it

The hard part, and it is chemistry rather than arithmetic: **a piece's two strands do not cover
the same bases.** Each end's overhang is single-stranded — present on one strand, absent from the
other — so flipping a piece moves its annotations by the overhang as well as reversing them, and
the amount is not recoverable from the piece's own lengths. It comes from where the two cuts fell.

So `Piece::shift` records it: the distance from where the top strand starts to where the bottom
strand's span ends, both on the molecule they were cut from. Mirroring an index `i` to
`shift - 1 - i` is then exact, and self-inverse, so a piece flipped twice has its annotations back
where they were. Bases that mirror outside the other strand are the overhang, and they are clipped
away — which is the right answer, because they are not on it.

Three bugs in that one number, each found by a test that insisted on the bases rather than the
coordinates:

1. **`bb - ta` taken modulo the molecule** is the overhang for an ordinary piece and the overhang
   *plus a lap of the plasmid* for the piece a single-enzyme digest gives, which covers the whole
   circle. The modulo threw the lap away and every annotation on that piece vanished on one flip.
   Counted as "where the bottom span starts, plus how long it is" instead.
2. **The offset is signed.** PstI leaves a 3′ overhang, so the bottom strand's span starts
   *earlier* than the top's, and a modulo turned "four bases before" into "4,357 bases after" —
   which inflated the mirror by a lap and lost every feature on a PstI/SalI piece.
3. **The mirror has to clamp, not give up.** A feature reaching into the far end's overhang
   mirrors to a negative start; the subtraction was in `usize`, and the underflow dropped the
   whole of `bla` rather than the four bases that are really missing. An annotation hanging over
   an edge is trimmed at the edge, like everywhere else in Ori.

The round-trip test was weakened once, deliberately, and that was the right move: it claimed a
perfect flip-flip and failed on a `tet` whose piece begins four bases inside a BamHI overhang. The
honest claim is "everything but the overhangs, and nothing moves that survives" — not a looser
mirror.

One trap in testing it: pBR322 carries **several features with the same label** (half a dozen
`echinomycin` sites, two mobile elements), so matching a round trip's output back to its input by
name paired the wrong ones, and the failure read exactly like a sign error. The test flips one
feature at a time now, on a copy of the piece carrying only that feature.

### A half gene says it is half a gene

A product showing `tet` where only half of tet is present is a quiet lie, and the worst sort: the
map looks right. Keeping the feature is still correct — the bases are there and somebody needs to
find them — so it is kept and marked: `ligate::TRIMMED` goes on as a `/note`, `Ligation::trimmed()`
lists the names (derived from the features, so it cannot disagree with what the product shows),
and the notice when you press Build names them: "…from an EcoRI + BamHI digest · tet cut through,
so the product has part of it."

`drive44.py` now also holds the product to having the vector's own genes on it, and `ligate`'s own
tests check the carried bases against the source molecule rather than the coordinates — `bla` in
the product is the same bases as `bla` in pBR322, read off both and compared. A coordinate out by
four is a feature pointing at somebody else's codons, and on a map it looks entirely correct.

## TA, and the bug it found in `ligate` (`ta.rs`, 2026-11-29)

The last everyday cloning method, and the smallest: Taq leaves a single non-templated **A** on
each 3′ end of its product, a T-vector waits with a single **T**, A pairs with T, done. No
restriction site, no primer tail, no homology arm.

**Designing it found a real bug in `ligate.rs`, four days old and in shared code.** TA joins a 3′
A to a 3′ T, and `End::joins` compared the two overhangs for **equality** — A is not T, so TA
could not be expressed at all.

The rule was simply wrong. Two protruding single strands anneal when they are **reverse
complements**, and `End::seq` reads each one 5′→3′ along its own strand. Nothing had noticed
because *every overhang left by a palindromic site is its own reverse complement*: GATC, AATT,
TGCA and GTAC satisfy both rules, and they are exactly the enzymes the module's examples and
tests are written about. BamHI against BglII, KpnI against Acc65I — all self-complementary, all
passing either way.

A non-palindromic cutter settles it with no argument: BsaI leaves ACCG against CGGT, so pBR322
cut once with BsaI was reported as unable to re-close — when a molecule cut once re-closing is
precisely the religation that phosphatase is in the protocol to prevent. `self_closes` was wrong
for every such enzyme, and with it the background-colony warning in `ligate::plans` and the one
`infusion` borrows.

**All 471 tests passed before the fix and all 471 after.** That is the whole lesson: the existing
tests could not tell the two rules apart, because every one of them was written about an enzyme
where the rules agree. The new test is therefore written over the **whole catalogue** rather than
a chosen enzyme — every molecule cut once must close again, whatever cut it was — and it asserts
that it saw at least one asymmetric overhang, so it cannot quietly decay into a test that only
meets self-complementary ends. Reverting the comparison makes it fail on Acc36I (CTGT against
ACAG), which is how it was checked to bite.

### What TA itself is, once the foundation is right

Almost nothing, and deliberately so. `ligate::insert_into` already answers "every way this insert
goes into this vector", and once the ends are built correctly it gives both orientations without
being asked. So `ta.rs` builds the two pieces and otherwise gets out of the way:

- **It is never directional.** Both vector ends are a T and both insert ends an A, so the insert
  goes in both ways and about half the colonies are backwards. Nothing can be done about that at
  the bench, so the panel does not complain about it — it answers the question it creates,
  *which digest tells the two apart*, by handing both molecules to `screen::tell_apart`. A gel
  that separates two constructs is one problem whether they differ by an insert or by which way
  round it went, and it was already solved.
- **A T-vector cannot close on itself**, which is its one advantage over a single-enzyme digest,
  and it is **derived**: T does not pair with T, so `self_closes` is false. Under the old equality
  rule two T ends compared equal and a T-vector was reported as re-closing — the exact opposite
  of the truth, and a second reason the `joins` fix had to come first.
- **The failure Ori cannot see** is the one that matters most: a proofreading polymerase (Pfu,
  Phusion, Q5) leaves a blunt product with no A, and blunt into a T-vector gives nothing at all,
  with no clue why. Nothing in the bases records which enzyme made them, so this is **stated as a
  condition of the method** rather than guessed at — and stated with the fix, which is twenty
  minutes with Taq and dATP rather than a redesign. `A_TAILING` holds that sentence in one place.

The vector is opened with a single cutter and given its T overhangs, which is how a home-made
T-vector is actually made (a blunt cutter, then Taq and dTTP) and reuses In-Fusion's picker.

Product length is vector + insert + **2**, because each junction's A:T is a base pair that was in
neither parent. `drive59.py` checks that number rather than trusting it, and checks the two
orientations come out the same length and give **different lanes** on the digest named — a digest
that cannot actually separate them would be a decorative answer.

479 core tests, 59 browser scripts.

## Gateway, and the database it turned out not to need (`gateway.rs`, 2026-11-29)

The fifth cloning method, and the one this file twice said could not be built — in two different,
contradictory ways. The roadmap called it "a day's work on the same `ligate.rs` foundation", which
it is not: Gateway cuts nothing and ligates nothing. And the note under `fusion.rs` called it the
one feature needing sequence data Ori could not have, which was the real objection and the better
one.

**That objection has an answer, and the answer is the design.** An `attP` site is ~200 bases of
phage lambda; a tool carrying a transcribed copy of a supplier's vector is wrong the day they
revise it, invisibly. But the sequences are already in the files — a Gateway vector ships as an
annotated GenBank file, because the att sites are the thing it is sold for. So Ori reads them off
the annotations, exactly as `fusion.rs` reads a fusion off the parts the file already names.
**Ori holds no att sequence anywhere.**

The crossover is derived too, and that is the part worth keeping. Recombination happens in a core
shared by the two partners — which is *why* they are partners — so the core is the longest stretch
the two annotated sites have in common. Ori finds it by looking. A site revised by its supplier
still works; a mislabelled one fails loudly rather than making a plausible wrong molecule.

### The fuzzy edge, and why it is harmless

Measuring the core rather than knowing it means a filler base beside it can match by chance, so a
20 base core reads as 21 and the crossover lands a base off a datasheet. That is safe, and the
reason took a test to state: **inside the core both parents read the same, by the definition of a
shared stretch**, so joining A's left to B's right gives the same molecule wherever in that
stretch the join is made. A fuzzy crossover cannot make a fuzzy product. The verdict therefore
reports what it measured instead of asserting 20, and `the_fuzzy_edge_is_harmless` pins why that
is rigour rather than sloppiness.

### Real vectors, which earned their place immediately

`tools/refs/pDONR221.gb` and `tools/refs/pDestTol2pA2.gb` are real files from the Tol2kit (see
`tools/refs/README.md`). Every synthetic fixture shares one weakness — the same person wrote it
and the parser, so it cannot disagree. These two disagreed twice before being used for anything:

- **`pDestTol2pA2` writes its qualifiers unquoted**: `/label=attR4`, not `/label="attR4"`. Legal
  GenBank, and a grep for `/label="` finds *nothing* in the whole file. A fixture would have been
  written quoted, because that is how the documentation shows it.
- **Its sites are numbered 3 and 4**, not 1 and 2, because MultiSite Gateway exists. A tool
  assuming two sites per vector is wrong about a vector people use every day.
- `attP2` in pDONR221 is annotated on the **complement** strand while `attP1` is not — the
  ordinary convention, not a special case to handle when someone complains.

The two do not react with each other (P against R, 1/2 against 3/4), which makes them a true
negative no fixture can give: nobody chose those labels to make a test pass. The BP reaction is
run against the real donor, with an attB partner built from **pDONR221's own cores** read out of
its `att1_shared`/`att2_shared` features — which is not a shortcut, since in a real BP the attB
sites arrive on primer tails somebody designed.

**The derived att lengths are the strongest evidence the arithmetic is right.** Ori was never told
how long an `attL` is, and the real BP gives attL1 = 98 bp and attL2 = 97 bp, against a real attL
of about 100. The by-product's attR come out at 158 and 160.

### Three versions of one annotation, two of them wrong

The new junctions have to be annotated, because an entry clone's `attL` sites are how it goes
anywhere next. Getting that right took three goes, and the failures are the interesting part:

1. **Zero-length.** `start == end` on a circular molecule is read by Ori as *the whole molecule*,
   so the entry clone was annotated `attL1` across all 3,292 bases. Every unit test passed: they
   asked whether the label was there, not how big it was.
2. **The core only.** Accurate, and useless — at 14 bp it falls under the 20 bp the feature list
   hides by default, so the one annotation the user needs was invisible on the molecule just built
   for them. **An annotation nobody can see is not an annotation**, and no assertion about the
   feature's existence would ever have caught it; the browser check did, by reading the list a
   person reads.
3. **What it is actually made of**: the part of one parent's site before the crossover plus the
   part of the other's after it, both read off the parents' own annotations. 98 bp, visible, and
   right.

### What it refuses

To guess where sites are (only labelled features count, and `att1_shared` is deliberately not one
— no B, P, L or R). To recombine a 1 with a 2 or a B with an L. And to decide which molecule to
turn over: both orientations are tried and the one rebuilding a core at *both* junctions wins.

Selection is checked as the other half of Gateway, because it is: the reaction always makes both
circles, and what makes a plate clean is the toxin landing on the by-product. ccdB on the product
means nothing will grow; ccdB nowhere means nothing kills the background. Both are said. The panel
picks its direction by that rule rather than asking the user, since it is derivable.

### And the thing a user actually does first

`drive58.py` covers Gateway and **pasting a sequence in**, because they meet: a pasted sequence
carries no annotations, so Gateway can do nothing for it. The check pastes raw bases the way they
come off a supplier's page — wrapped, mixed case, no header — and holds Ori to the sequence really
being there in order, the map drawing, every tab still working, and Gateway **saying why it cannot
help and what to do instead**.

That last one failed the first time. The guidance only appeared when *neither* molecule had att
sites, but the real case is one of them: somebody pastes their gene and opens a real vector
against it. They got a terse error instead of the fix. `missing_sites` now names which molecule is
bare.

471 core tests, 58 browser scripts.

## In-Fusion, and why it is not a `Method` (`infusion.rs`, 2026-11-29)

The fourth cloning method. The vector arrives cut, the insert is amplified with two primers whose
5′ tails copy the vector's own ends, and the join leaves no scar — so nothing has to match between
the two molecules, which is exactly the case restriction cloning has to refuse.

It is the same chemistry as Gibson, so the first question was why it is not
`assembly::Method::InFusion`, three lines instead of a module. Two reasons, and the second is the
whole of the feature:

- `assembly::design` designs primers for **every fragment it is given**, vector included. That is
  four primers and two PCRs where the bench runs one. The answer here is exactly two primers,
  because the vector is cut, not amplified.
- `assembly::Fragment` is a bare run of bases **with no ends**, so it cannot know where the
  vector's strands actually stop. A `ligate::Piece` can, and that is the arithmetic: **a piece's
  two strands do not cover the same bases**, so the last 15 bases of the strand the primer copies
  are not the last 15 base *pairs* of the duplex.

Cut with PstI, whose 3′ overhang protrudes on exactly that strand, the two differ by four bases.
Four bases out is a primer that looks entirely right on a map and anneals to nothing in
particular. `an_overhang_moves_the_arm_and_the_duplex_is_the_wrong_place_to_measure` pins it.

**Probing the real geometry corrected a wrong assumption in that test**, and it is the lesson
worth keeping: a circle cut once cuts *each strand* once, so both strands are the same **length**
and only the bases they cover differ. The first version asserted `top.len() != bottom.len()` and
failed on a molecule that was entirely correct. Comparing lengths cannot see an overhang;
`top.ends_with(right.seq)` can. (The probe also showed the asymmetry: for a 3′ overhang the top
strand protrudes, and for a 5′ one it is recessed and the protrusion is on the bottom — the arm is
right in both cases, but only the 3′ case distinguishes it from a duplex measurement.)

The product is built as `vector.top ++ insert`, the same construction `ligate::insert_into` uses,
so the two methods cannot disagree about what the plasmid is, and the vector's annotations come
through.

**What it refuses.** To pick the insert's ends. To pick which piece of a digest is the vector
(`ligate::plans` ranks digests; a person chooses). And **to invent a melting temperature the arms
must clear** — fifteen bases of an AT-rich vector end melt near 30 °C and the kit works anyway,
because an exonuclease rather than annealing holds the join together before transformation. A Tm
threshold borrowed from Gibson would condemn designs that are fine. The arm length is an input
with the usual default, like every other number in Ori a supplier could change tomorrow.

Directionality is stated **as a property of the method rather than a finding**, because that is
what it is: the arms come from opposite ends of the vector, so a product carrying one at each end
can only have gone in one way round. A `directional: bool` that is always `true` would be a field
with one value. The single case where it stops being true — a vector whose two ends read alike —
is warned about rather than silently changing tune, since the reader is deciding whether to screen
for orientation at all. No digest of pBR322 gives such a vector, so that test builds one by hand.

The other warnings are each a day lost: an arm occurring twice in the product; a vector whose own
ends are compatible and will close empty; an insert that **already carries an arm**, so the product
would gain those bases twice and nothing would say so.

The panel sits directly under the restriction-cloning table and shares its two inputs, because it
answers the same wish in the case that table has to refuse. The enzymes offered are the ones
cutting the vector **exactly once** — the method's own shape, since the arms are designed to match
whatever the cut turned out to be. A double digest would avoid the empty re-closing it warns
about; not offered yet.

**`drive57.py` checks the junction, not the arm.** Searching the product for the arm alone proves
nothing: the whole vector is in the product, so a wrong fifteen bases would be found too. The
**whole forward primer** *is* the upstream junction — its tail is the arm and its annealing half is
the start of the insert — so searching the product for the primer as ordered is the test an
off-by-four arm cannot pass. Driven through Ori's own Find, on both strands.

Running it picked **AatII**, which is the enzyme the catalogue's own gotcha is written about, and
its 3′ overhang is visible in the tail: `AGTGCCACCTGACGT` ends in the `ACGT` that sticks out.

Two things the panel does **not** do, deliberately: it renders no verdict and no primer cards
until an enzyme is chosen, which is what keeps a second `.verdict` off a tab other scripts read
(the trap that broke fourteen checks when the ordering card was added); and its warnings are
`p.warn`, not `ul.warnings li`, which every assembly-tab script reads page-wide.

455 core tests, 57 browser scripts.

## Will these two parts read as one protein? (`fusion.rs`, 2026-11-23)

A tagged construct lives or dies on two things a map cannot show, and both are arithmetic on
annotations the file already carries — so this needed no database and no new sequence data, which
is why it could be built at all (That used to name Gateway as the one
that could not be. It was wrong, and `gateway.rs` is the answer: a Gateway vector's att sites are
annotated in the file too, so the same trick works there.)

- **Frame.** The bases between the two parts have to be a whole number of codons. A restriction
  site added to a primer is three, four or six bases, and only three and six keep frame — which is
  the real reason a six-cutter is the forgiving choice for a fusion junction.
- **A stop codon in the way.** In frame and still dead: an insert amplified with its native stop
  codon, cloned in front of a C-terminal tag, makes exactly the protein you asked for and none of
  the tag. Every base right, the map right, the western blank.

### What it refuses to do, which is the whole design

**It does not guess what you meant to fuse.** Two CDS features on the same strand are usually two
proteins. A tool that cried "out of frame" about a plasmid's resistance marker would be switched
off within a day, and it would be right to switch it off. So there are two ways in:

- `check(p, up, down)` answers about a pair *you* name. Always an answer, never a guess, because
  you did the naming.
- `candidates(p)` offers only the pairs where the file itself says a fusion was intended: same
  strand, within `MAX_GAP` (30 bases, ten codons) in reading order, and **the upstream part does
  not end in a stop codon**.

That last rule does all the work, and it is the file's own statement rather than ours: a CDS
annotated with its terminator is a finished protein saying so. It holds on real annotation —
every CDS on pBR322 (tet, ROP, bla, one of them reversed) ends in a stop, so nothing there is
offered, which `a_real_plasmid_is_three_proteins_and_no_fusions` pins.

Its blind spot is named rather than papered over. An insert that *does* carry its stop codon in
front of a tag is the second failure above, and nothing in the file says whether that stop was
deliberate. Asked directly, `check` says so; unasked, `candidates` does not raise it, because the
same evidence describes every ordinary pair of genes on every plasmid.

### Three things the arithmetic had to be told

1. **A region that starts where it ends is the whole molecule** to `region_len`, which is right
   for a feature going all the way round a circle and wrong for a junction. Two parts abutting is
   the commonest junction there is, and it was coming back as a gap of the entire plasmid.
2. **The frame is the answer even when a stop is also there** — but only when that stop is in the
   junction. A stop found past the end of the upstream part in a wrong frame is an *artefact* of
   that frame: it will not exist once the frame is fixed, so naming it sends somebody to edit a
   base that is not the problem. A stop *inside* the upstream part is the opposite: it is in the
   frame being read by definition, so it is real, and it is in front of everything. Hence
   `Fusion::terminator`, and the terminator answered ahead of the frame.
3. **A made-up plasmid needs a backbone.** With nothing but the two parts on it, each abuts the
   other on a circle — the tag follows the insert as truly as the insert follows the tag — so
   every pair was a candidate in both directions. The fixtures carry 300 bases of backbone now,
   like a plasmid.

### Reading the sentences found the rest

Printing six verdicts and reading them, which is becoming the most productive twenty minutes of
every feature here:

- "the protein runs into nonsense and **stops after 8 residues**" about a protein whose first
  seven residues are exactly what somebody ordered. The count is past the end of the upstream
  part now.
- **"stops" when nothing stops it.** A stretch can be stop-free in more than one frame — `GCA`
  repeated reads `AGC` shifted — and then the molecule makes a protein rather than nothing: the
  wrong one, with none of the downstream part's codons in it. The sentence was claiming a stop
  codon nobody could have found. The fixture for the browser check landed in exactly that case by
  accident, carving its parts out of tet's stop-free frame, and caught it.
- And the one the browser found: asked about pBR322's `tet` and `ROP`, it said ROP was two bases
  out of frame and offered to **add one base at the junction** — arithmetic correct, advice
  absurd. `tet` ends in its own stop codon six hundred bases earlier, and the two are 638 bases
  apart. Both halves are fixed: the terminator is the answer, and any verdict about parts further
  apart than `MAX_GAP` now ends with "they are N bases apart, which is no linker — check these are
  the two parts you meant."

### In the app (`drive55.py`)

Under the feature list, because that is where the parts are, and **silent unless the molecule has
two coding parts** — a panel that announces it has nothing to say is noise on every plasmid that
was never a fusion.

Each answer shows the junction as protein (`…LALYALMQFLCA|PVLGALSDRFGR…`, twelve residues either
side of the bar), which is the only part of a 400-residue fusion anybody reads, and out of frame
the residues after the bar are the wrong frame's own — the claim made visible rather than
asserted.

**The stop codon it names is the stop codon it selects.** "Select the stop codon" selects those
three bases on the molecule, so Delete is the next keystroke rather than a hunt through four
thousand bases for position 492. `drive55.py` checks that by reading the base counts the details
pane shows for the selection and comparing them with the codon the answer named — the artifact,
not the markup, the same rule as the gel in `drive54.py`.

The fixtures (`mkfusion.py`) are pBR322 with two extra CDS features and **not one base changed**,
carved out of tet's own reading frame: real DNA, invented annotation, the same bargain as
`mkstuck.py`. The third one's stop codon is found by searching the sequence for a stop with
clean flanks rather than chosen, which is how the position in the verdict (492) is the molecule's
and not mine.

## The enzyme catalogue

603 enzymes, generated by `tools/gen_enzymes.py` from REBASE through Biopython into
`ori-core/src/enzyme_table.rs`. **That file is generated — do not edit it by hand**; change the
generator and run it, then `enzyme_check.py`:

```sh
uv run --no-project --with biopython python tools/gen_enzymes.py
uv run --no-project --with biopython python tools/enzyme_check.py
```

It was 53, transcribed by hand. Those 53 live on in the generator as `STAPLES`, doing two jobs:
they are the oracle the offset formula is checked against (it must reproduce all 53 or nothing is
written), and they are the preference when several enzymes do the same thing.

**What is left out, and why each is a judgement rather than a filter:**

- **Enzymes nobody sells.** An enzyme you cannot buy is one you cannot use. 465 of them.
- **The eleven type IIG enzymes that cut on both sides of their site.** Ori's two offsets cannot
  say that, so they are omitted rather than written down wrongly.
- **Nine that cut more often than every 256 bases.** Five are methylation-dependent — AbaSI,
  MspJI, FspEI, SgeI, LpnPI — and REBASE gives their site as a stub that does not mean what it
  looks like: **AbaSI reads "C"**, so taken at face value Ori would have cut at every cytosine in
  the plasmid. They need a modified base to cut at all, which is context a sequence cannot
  supply. The other four (CviJI, CviKI_1, FaiI, SetI) are real four-base degenerate cutters that
  would put 65 sites on a 4 kb plasmid.

**The offsets come from REBASE's `fst5`/`fst3`, never from parsing `elucidate()`.** 27 commercial
enzymes carry padding on the front of that diagram — Sau3AI reads GATC and draws as `N^GATC_N` —
so counting bases before the mark anchors to the padding and is silently wrong by one. MlyI is
worse: `GAGTC^_` omits the five bases the enzyme reaches past its site altogether. In Ori's
convention, both offsets counted from the first base of the site:

    cut_top = fst5          cut_bottom = len(site) + fst3

`enzyme_check.py` had that same elucidate bug and now reads the same fields, so the table
comparison only guards against the generated file drifting. **The genuinely independent check is
the one against `search()` and `catalyse()`** — 1,206 cut-position comparisons and 173,928
digests, all agreeing — and it found two more Biopython inconsistencies in MlyI and SchI.

### Most names are not a new choice

603 enzymes cover **241 distinct cut behaviours**; eight read GATC identically. Every ranked
suggestion would have offered the same answer eight times and pushed the genuinely different
options off the end. So one enzyme per behaviour carries `prototype: true`, and suggestions
iterate `enzymes::prototypes()` — excisions, the ligation planner, silent sites, Golden Gate, and
both enzyme lists in the UI. Everything else stays in `ENZYMES` and findable by `by_name`,
because somebody owns DpnII and not MboI; `enzymes::alternatives` is how a suggestion names them.
All 53 staples won their own groups, so no familiar name was displaced.

**KpnI and Acc65I are two behaviours, not one.** Same six bases, cut to leave the same four
letters at opposite ends of the strands. `same_cut` compares the site *and both offsets*, so
neither stands in for the other and both are offered — the trap this whole idea could have fallen
into, pinned by a unit test and again by `drive51.py` on pUC19's MCS.

`find_all` searches once per behaviour and copies the result to the other names, which is two
searches in three saved: 10 ms over 603 enzymes where it was 26 ms over 53.

### Three bugs the expansion found, all older than it

1. **The planner offered digests that cannot exist.** AatII and ZraI both read GACGTC, cutting
   5/1 and 3/3, so a digest with both cuts every site twice two bases apart. On pBR322 that gives
   *exactly two pieces* — so counting pieces cannot see it — whose top strands are 2 and 4,359
   bases against bottoms of 4,359 and 2. `Piece::could_exist` asks what does catch it: a
   fragment's two strands differ only by its overhangs.
2. **The excision list hid a whole kind of answer.** Two dozen three-band digests a base or two
   tighter than the best clean two-band one filled all 24 slots, and pUC19's MCS went from six
   two-band options to none. The cap now keeps the simplest answer of each kind and fills the
   rest by rank. A two-band digest is the one somebody can run and read off a gel.
3. **`type_iis` cast `cut_top` to `usize`**, which would turn a negative offset into a huge one
   and call the enzyme type IIS. Latent — no enzyme in the table cuts upstream of its site — and
   a signed comparison now.

### The UI after eleven times the enzymes

`drive51.py` is the check. Two limits, each naming what it leaves out:

- **One row per distinct cut**, with "+6" and the names on hover.
- **Only enzymes cutting three times or fewer**: 75 rows on pBR322 rather than 180, and 76 digest
  chips rather than 181. Past three an enzyme is a mapping curiosity, not an answer to "which
  should I use".

A search looks through all 603 names and ignores the cut limit, since by then the user has named
the enzyme. A search that finds nothing says *which* nothing — "no site in this molecule" and "no
enzyme here is called that" send somebody to different places, and the second says what the
catalogue excludes so a missing name is not a mystery. An enzyme added to the digest from the
search keeps its chip however often it cuts, which is how the picker's limit is reached past.

## Primer Tm, and the convention behind the number

`primer.rs` is the SantaLucia (1998) unified parameters with that paper's salt correction, and
the numbers it prints are **Primer3's**, which was settled by reading `primer3/src/oligotm.c`
rather than anybody's description of it. In its `santalucia` salt branch a non-self-complementary
oligo gets `log(DNA_nM/4000000000.0)` ("Equation B") and a self-complementary one
`log(DNA_nM/1000000000.0)`, both after `delta_S += 0.368 * (len - 1) * log(K_mM / 1000.0)`, with
R as 1.987 and `ds += 14` before `delta_S = ds * -0.1` for the symmetric case — the -1.4 Ori
adds. Ori does every one of those, both branches included.

So Biopython's defaults (`dnac1=250, dnac2=25`) are the ones using a different convention, and
Ori reads 1.2–2.4 °C below it. **That gap is not a tolerance to widen and not a bug to fix**:
Ori's `k` is `CT/4`, Biopython's is `dnac1 - dnac2/2`, so `tm_check.py` hands Biopython equal
strands of `CT/2` to make the two `k` equal and compares the tables alone, then reports the
default-to-default offset separately so it stays visible. A user checking a primer against
Primer3, or anything built on it, sees Ori's number.

## How the code is laid out

- **`ori-core`**: all the biology. It has no UI.
  - `plasmid.rs`: model and loaders
  - `assembly.rs`: Gibson / Golden Gate. `design()` is pure: fragments in, assembled plasmid +
    primers + junction warnings out. Both methods assemble to the plain concatenation of the
    fragments; only the junction chemistry differs. The module header explains the primer tails.
  - `domesticate.rs`: mutating an enzyme's sites out of a sequence. `plan()` / `plan_with()` are
    pure: they return
    the new sequence plus a `Change` per base with the reason (silent in a named CDS, bare DNA, or
    inside some other feature), and an `Unfixable` for any site it refuses to touch. A candidate is
    accepted only if the whole sequence ends up with *fewer* target sites, which is what stops a
    change quietly creating a site somewhere else. Reading frames come from `reading_frames()`:
    the CDS features (honouring `codon_start`), or, for a sequence with none, its own ORFs — see
    "Pasted sequences". A CDS whose length isn't a multiple of 3 has been clipped, so its frame is
    unknown and its bases are refused rather than guessed at. Synonyms are ranked by
    `Host::relative_codon_usage`, not raw usage, which can't be compared between amino acids. `Fragment::domesticated` wraps it for assembly and freezes the junction overhangs.
    `plan_with` additionally takes a `Tolerance` and fills `Unfixable::rescues` — see "Rescue".
    `assembly::overhang_clash` / `suggest_shifts` / `shifted` are the junction-moving trio —
    see "Overhangs". `plan_with` takes its host and protein model in one `Advice` struct.
  - `snapgene.rs`: the `.dna` reader and writer. `Plasmid::parse` sniffs the leading packet and
    dispatches here; `to_snapgene` goes the other way and takes the feature palette as a closure,
    so the core stays free of the app's colours. The module header documents the packet layout
    and the two awkward parts: qualifier text is HTML inside XML, and a feature through the
    origin is a descending range. See "Writing .dna" below.
  - `library.rs`: the set of constructs, and the one GenBank file they travel in. `add` never
    overwrites; names are normalised on the way *in*. See "The library".
  - `history.rs`: revisions — what changed, when, who says they did it — and `describe`, which
    turns two versions of a construct into the sentence a person reads. Also a GenBank file,
    one record per revision, metadata in the DEFINITION line. See "Version history".
  - `sync.rs`: merging two people's copies so they converge. Depends on both of the above and on
    nothing in the app. `merge` is pure, which is what lets the tests state convergence
    directly. See "Two people, one library".
  - `edit.rs`: `replace`, `insert`, `delete` with feature remapping and an `EditReport`, plus
    `substitute` for same-length point changes, which remaps nothing at all
  - `genbank.rs`: export
  - `find.rs`: motif search, as bases or as residues — see "Searching"
  - `stats.rs`: base counts, molecular weight, and the GC extremes over a rolling window
  - `optimize.rs`: codon optimisation and the codon adaptation index — see "Codon usage"
  - `silent.rs`: writing an enzyme site *into* a gene silently — see "Silent sites"
  - `excise.rs`: the digests that release a region whole on a band you can pick out
  - `align.rs`: putting a sequencing read where it belongs, either strand, through the origin
  - `ab1.rs`: reading Sanger trace files, with the quality scores that make them worth reading
  - `verify.rs`: the verdict — confirmed, differs, or not fully read — and the evidence
  - `record.rs`: that verdict as a file to keep, for a batch record
  - `ligate.rs`: restriction cloning — which ends join, which way round, and which digest to use
  - `sequencing.rs`: a primer set that reads the whole molecule — see "Sequencing"
  - also `enzymes`, `orf`, `primer`, `digest`, and `dna` (which holds the genetic code,
    `synonyms()`, and the eight `Host` codon usage tables — see "Codon usage")
  - Coordinates are 0-based half-open. A region through the origin on a circular plasmid has `end <= start`.
- **`ori-app`**: the Dioxus web UI.
  - `main.rs`: the `Ori` context. Signals hold state, and memos compute sites, ORFs and primer hits.
    - `ori.edit()`, `ori.mutate()` and `ori.annotate()` are the only ways the plasmid changes.
      Each pushes an undo step. `mutate` is for substitutions: same length, so every coordinate
      including the selection's is still valid, and it deliberately leaves the selection alone.
    - `doc` is bumped only on load. It keys the map, so edits keep the zoom.
    - Keyboard lives in one `document::eval` listener that posts strings back: Ctrl+Z / Ctrl+Shift+Z
      / Ctrl+Y / Ctrl+S, and Escape to clear the selection. It ignores keys typed into a field.
    - `ori.home()` goes back to the start screen, from the wordmark and from the `⌂` button. It
      confirms through `window.confirm` when the plasmid is dirty, and `close()` underneath it is
      the mirror of `open()` — same fields, cleared — so a field added to one belongs in both.
      Staged assembly fragments are the deliberate exception and are kept.
  - `map.rs`: the SVG map, as a ring or a line. Geometry is memoized and ignores hover,
    selection and zoom.
    - A `Frame` decides whether a base becomes an angle or an x, and everything else — drag,
      zoom, highlight, tooltip — is written once against that rather than twice.
    - Offsets from the backbone are signed: + is outward on the ring and upward on the line.
    - The ring fills a fixed square canvas; the line sets the viewBox to fit its content, so a
      sequence with few labels doesn't sit in a tall empty box.
    - On screen the ring is capped in height (CSS, `calc(100vh - 380px)`) so the sequence view
      stays visible. Raise that number for a smaller map and more sequence.
    - Highlighting is generated CSS on `data-key`.
    - Zoom is a CSS transform. `--inv` keeps labels a constant size.
    - `finish_drag(released)` ends every drag. `released` is false on mouse-leave, which is what
      stops the pointer wandering off the map from counting as a click and clearing the selection.
  - `details.rs`: the selection card and `EditBox`.
  - `seqview.rs`: the base-level view. `layout()` is pure and unit-tested. Everything is placed in
    character columns via `--cw` (one monospace char in px, observed with `onresize` on a hidden span).
    A `Frame` is one translated reading frame — an annotated CDS, or an inferred one from
    `inferred_frames()` — and `AaLine.sel` is what the line stands for, which is why it holds a
    `Sel` rather than a feature index.
  - `panels.rs`: the Features, Enzymes, Primers, Digest and Assembly tabs.
  - `assembly_panel.rs`: the Assembly tab. Staged fragments live in `ori.assembly` so they survive
    tab switches and file loads; `ori.open()` shows a plasmid we built rather than one we parsed.
  - `gel.rs`: the gel image.
  - `library_panel.rs`: the Library tab. The library itself lives in `ori.library`, so it
    outlives both the tab and the file on screen; `localStorage` is written through
    `Ori::persist_library`. See "The library".

## Codon usage

`dna::Host` is a codon usage table plus who it came from. Eight of them ship, counted by the
Kazusa codon usage database over GenBank CDSs; `HOSTS` lists them, cloning strain first, and
`Host::ecoli()` is the default everywhere one isn't chosen.

Why it earns its place rather than being a decoration: **the host changes the answer.** pBR322's
only BsaI site sits on *bla*'s G239 (GGG), and domesticating it gives three different codons
depending on who you are expressing in — GGC for *E. coli*, *B. subtilis*, human and CHO, GGT for
yeast, *Pichia* and Sf9, GGA for *Arabidopsis*. All silent, all clear the site, and three of them
are the wrong choice for any given bench. `drive12.py` asserts exactly that, and
`a_different_host_picks_a_different_synonym` pins the same thing in core.

Things to know before touching it:

- **The host only ever breaks a tie *in domestication*.** Which synonyms exist is the genetic
  code's business, so every host clears the same sites. That makes a wrong host *quiet* — the
  construct is correct and slow — which is the whole reason the picker is visible in the panel
  instead of a constant.
- **In `optimize` the host is the whole decision.** `optimize::optimize` rewrites every codon that
  has a choice as the host's favourite, and `optimize::cai` reports the codon adaptation index
  (Sharp & Li) before and after, leaving out the codons with nothing to choose between — the three
  stops, and Met and Trp. It deliberately leaves the stop codon as written (a stop is not a
  residue), refuses a CDS whose coding length isn't a whole number of codons (it's clipped, so
  nobody knows where its codons begin — the same refusal `domesticate` makes), and ignores enzyme
  sites, because whether a new one matters depends on the molecule around the gene, which the
  function never sees. Optimise, then domesticate.
- **The host lives in `Ori::host`, app-wide**, not in `AssemblyState`. Domestication breaks ties
  with it and optimisation is decided outright by it, and two controls that could disagree about
  which organism you're expressing in is a way to get a quietly wrong answer. The Assembly tab's
  picker and the details card's are two views of one value.
- **`Advice` exists so the signature stops growing.** `plan_with` now takes one struct holding the
  host and the protein-model `Tolerance`, both defaulting to the quiet option. They are both about
  choosing between changes rather than about what counts as one; put the next such thing there too
  rather than adding a seventh argument.
- **The tables are transcribed data, so they are checked two ways.** The unit test asserts each
  sums to 1000 and has a codon for every amino acid, which catches a mangled number.
  `python tools/codon_check.py` re-downloads all eight from Kazusa and compares every entry, which
  catches a plausible wrong one. It passes with all seven new tables matching exactly.
- **Sample sizes vary by three orders of magnitude** — 38,777 codons for Sf9 against 40,662,582
  for human — so `Host::codons` is carried and shown in the panel. A ranking off the Sf9 table is
  a much weaker claim, and the reader should be able to see that before acting on it.
- **The *E. coli* table is the only one that can't be re-checked against itself.** It is the
  classic Kazusa K-12 set (4,290 CDSs); what Kazusa serves under that name today is a 14-CDS stub.
  `codon_check.py` compares it to W3110 (4,332 CDSs, the same organism recounted), which agrees
  everywhere to within 0.5 per thousand. Don't "fix" it by pulling the 14-CDS table.

## Auto-annotation

Scoped 2026-11-13, no code written. The feature is: open an unannotated sequence and have the
standard parts named — AmpR, the pUC origin, lacZα, a T7 promoter. It is SnapGene's headline
trick and the one thing Ori can't do with a blank map.

**Don't restart the old approach.** The ten GenBank vectors in `tools/refs/` were a attempt to
harvest a feature library out of other people's annotations. Measured: 645 feature lines across the
ten, but only 62 distinct names, several of them junk (`conflict`, `BglII linker`, "derived from
cloning vector pBR322"), and the same β-lactamase under five names (`bla`, `blaTEM`,
`beta-lactamase`, `Tn3 beta-lactamase gene site`, "confers ampicillin resistance"). Boundaries
disagree between files too, so the same feature would land with different extents depending on
which reference matched. Ten *E. coli* cloning vectors cannot be a library.

**There is a real library, and it is the ancestor of SnapGene's.** GenoLIB (Adames et al., NAR
2015) was built from ~1,900 widely used plasmid files: 112 categories, 17 libraries, published in
SBOL. pLannotate's paper states that SnapGene's feature database was first constructed as GenoLIB,
and pLannotate searches a compiled GenoLIB set of **13,240 features with BLASTN at a 98% identity
cutoff**.

That 98% is the finding that matters here. Engineered parts are *copied*, not inherited, so naming
them is near-exact matching rather than homology search — which is implementable in WASM with a
k-mer index over a bundled library, no aligner required. Rough size: 13k features at a few hundred
bp is single-digit MB raw, well under the 37 MB the protein model already asks for, and it could
ship bundled rather than fetched.

pLannotate's other three databases answer different questions and are not this feature: FPbase
(762, DIAMOND) and Swiss-Prot (547,899, DIAMOND at 10% identity) are protein homology, Rfam (3,940,
Infernal) is covariance models for ncRNA. All three need real aligners; none belongs in a browser.

**What is actually unresolved is the licence, and that is the decision to take before any code.**
- pLannotate's *code* is GPL-3.0 — so its code can't be copied into Ori, though that doesn't
  restrict using data.
- The *feature data* has no stated licence in either the paper or the repo, and the pLannotate
  paper describes the set as SnapGene-derived. That provenance is the problem: a database
  descended from a commercial product's curation is not obviously redistributable in a bundled app.
- Rfam is CC0 and UniProt/Swiss-Prot is CC BY 4.0 (attribution), both fine to ship — but they are
  the ones Ori doesn't need.
- The databases themselves ship as a GitHub release asset of the pLannotate repo:
  `.../releases/download/v{version}.0/BLAST_dbs.tar.gz`, fetched by `plannotate setupdb`. So they
  are obtainable; what they are *licensed* as is the question, since they arrive from a GPL-3.0
  repository with no separate statement.
- **And Ori is MIT** (`license = "MIT"` in the workspace Cargo.toml, though there is no LICENSE
  file yet). Bundling GPL-3.0 data into an MIT-licensed app doesn't work in that direction: it
  would relicense Ori. That is the decision, and it is a licensing one, not an engineering one.
- Still unchecked: whether GenoLIB's original dataset can be had from its own 2015 source, separate
  from pLannotate's compilation of it, which might carry friendlier terms.

**The other half of the problem is not legal.** Everything else in Ori reports a measurement — a
cut site, a Tm, a CAI, a constraint score. Naming a feature *asserts an identity*, and a map
labelled AmpR over a kanamycin cassette is worse than a blank map because nothing downstream can
tell. If this is built, it needs the hedge the protein strip and the inferred frames already have:
the identity shown as a match against a named reference with its percentage, not as a bare label.
That is also the shape of the smaller version worth considering first — "this 1,200 bp stretch is
98% identical to pBR322 86..1276" is a measurement, and needs no curated library at all.

## Naming parts by measuring them (`annotate.rs`, 2026-11-29)

Auto-annotation, built at last — but only the half that needs nobody's permission. **The
licensing decision above is untouched and still open.** Nothing here uses a curated library, and
none was downloaded.

What was built is the smaller version the section above already identified as worth doing first:
*"this 1,200 bp stretch is 98% identical to pBR322 86..1276" is a measurement, and needs no
curated library at all.* The references are **sequences the user already has** — their library,
the file open beside this one. For a team that is not second best: constructs on one bench are
made from each other, so an unannotated backbone is usually annotated already three entries away,
under the name that team uses, which no public database knows.

Near-exact matching is the right tool because **engineered parts are copied, not inherited** — an
AmpR cassette moved between vectors is the same bases, not a homologue. `align` already places a
few hundred bases on a molecule on either strand for sequencing reads, so it is reused whole: no
new aligner, no scoring matrix.

**It reports a measurement and never a bare label**, which is the whole design. Everything else in
Ori reports something measured; naming a feature asserts an identity, and a map reading `AmpR`
over a kanamycin cassette is worse than a blank map because nothing downstream can tell. So every
hit is `bla — 100% of pBR322 3293..4153`, and the provenance goes into the annotation's own
`/note`, so it survives being saved and mailed to somebody. `suggest` proposes and `apply`
accepts; Ori never does the second on its own.

### Three bugs, and which kind of test caught which

- **A unit test caught the strand.** `feature_seq` already returns a part read 5′→3′ along its
  own strand, so composing that with the alignment's strand double-counts. Every reverse-strand
  gene was placed the right way up on the wrong strand — `bla` came back as the reverse
  complement of itself, on bases that were otherwise exactly correct. The alignment's strand *is*
  the answer.
- **Running it for real caught two more, and every assertion was happy with both.** Against three
  real vectors the verdict read *"covering 164% of mystery.gb"*: coverage summed overlapping
  proposals instead of taking their union. And the same gene arrived three times under three
  names — pBR322's `bla`, a Gateway vector's `ampR`, and a `mobile_element` over the same 858
  bases — because deduplication matched on the label as well as the stretch.
- **The browser check caught a design error, not a coding one.** `suggest` skipped any reference
  whose bases equalled the query's, on the reasoning that "a molecule cannot recognise itself".
  That is wrong: holding pBR322 in your library and opening an unannotated copy of pBR322 is the
  single most useful thing the feature does. What makes a hit redundant is the query *already
  carrying that annotation*, which `already` answers directly — so the identical-but-bare file is
  fully recognised and the identical-and-annotated one offers nothing fresh, with no special case
  for either.

### One stretch is one proposal, carrying the other names

The fix to the third-name problem is worth more than the bug. Two files agreeing that a stretch is
*something* while disagreeing about what to call it is the strongest evidence this module can
produce, and one of those names is probably the reader's own — so the alternatives are shown
rather than collapsed. It correctly reports `pUC ori` **also called colE1 ori**, which is true:
the pUC origin is a colE1-type origin. A vague kind never wins the name over a specific one
(`mobile_element` loses to `bla` over the same bases), and ties break deterministically so the
answer does not depend on the order the references arrived in.

### Trap worth remembering

The placement test finds its reference feature **by position, not by name**: pBR322 labels four
different features `bla` — the gene, the CDS, the signal peptide and the mature peptide — so
pairing them by name compares one span against another and reads exactly like a strand bug. This
is the same trap the `ligate` round-trip tests hit, and it caught me a second time.

Also: the Features tab lists computed ORFs alongside the file's own annotations, so counting rows
calls a stripped file "14 features" when every one is an ORF Ori worked out for itself.

489 core tests, 60 browser scripts.

## The library

A library is **one multi-record GenBank file**, and everything else follows from that choice.

- It is not a database and not a format of Ori's own, so a team shares it through whatever they
  already have — a network drive, a git repo — with no server, no account, and no sequence
  leaving the building. That last part is the thing a hosted editor cannot offer, and it is why
  industry is the market (see the top of this file).
- Every tool reads it, so the library isn't locked inside Ori.
- It diffs as text, which answers "who changed which construct" long before Ori has an audit
  trail of its own.
- The cost: GenBank has no free-standing primers, so a library's primers ride on the construct
  they were designed against.

`Library::add` **never overwrites**. The same construct twice is recognised and ignored; a
different construct under a name already taken goes in as `name_2`. In a shared library the thing
already there may be a colleague's, and silently replacing it would lose work nobody asked to
lose. `replace` exists and has to be asked for.

Names are normalised **on the way in** (`safe_name`), not on the way out. A GenBank LOCUS line is
split on whitespace, so "only theirs" cannot survive as such; normalising at save time would
quietly rename every construct the first time a library was reopened, and `add` would then see a
new name and make a second copy of each.

In the browser it lives in `localStorage` under `ori.library.v1`, as that same GenBank text.
Two things guard it, and both were bugs first:

- **Nothing is written until the stored library has been read back** (`library_ready`). Otherwise
  the empty library of the first frame is saved over a full one.
- **A read that fails does not raise that flag.** Unreadable storage, or text that won't parse,
  leaves `library_ready` down for good, so the only copy is never overwritten by the empty
  library sitting in front of the user — who is told, and told to export.
- Anything added in the moment *before* the stored library lands is merged into it rather than
  replaced by it, since `add` can't lose either side.

## Version history

The library says what the team has; the history says how it got that way, and lets somebody put
back a construct that was edited or deleted by mistake. `ori-core/src/history.rs`.

**A revision keeps the whole construct, not a patch.** Patches are smaller, but a chain of
patches is only as good as its weakest link, and the one moment this feature has to work is the
moment somebody has already lost something. A snapshot restores on its own even if every other
revision in the file is corrupt. `History::trim` is what keeps the total bounded, and it will
drop detail but **never the last revision of any construct** — a construct removed months ago is
exactly the one somebody comes back for.

**It is a file, for the same reasons the library is.** One multi-record GenBank file, one record
per revision, `ori-history.gb`. The when, the who, the verb and what changed ride in the record's
DEFINITION line as `ori-rev|at|who|verb|construct|note|description`, so somebody who opens it in
SnapGene sees them written out rather than an unexplained pile of near-identical plasmids. A
record *without* the tag is kept as an undated import rather than refused: losing a construct
because it has no provenance would be the worst possible behaviour for a feature whose job is
not losing things. Two copies merge by **union** (`History::merge`), since neither side of a
shared drive is authoritative and union is the only answer that loses nothing.

**"Who" is a name the user types and nobody verifies.** With no server there is nobody to verify
it against. It is a label on a bench: it tells a colleague who to go and ask, and it is not
evidence. The doc comments and the UI footnote both say so rather than letting a reader assume
otherwise.

### The English is the product

"pUC19 changed" is worth nothing. `describe` exists to produce the line somebody reads and says
"that was me, and it was wrong", and real data is what shaped it:

- **Deleting six bases from pBR322 shifts thirty-nine downstream features**, and the first
  version listed every one — forty-two lines, with the one real change invisible among them. A
  feature carried along by an edit elsewhere has not been changed; the coordinates moved under
  it. Those are counted, not named.
- **Matching has to prefer the shift over the coincidence.** pBR322 has twelve `echinomycin`
  sites, and after a six-base deletion one lands exactly where its neighbour used to be. Pairing
  features by position first marries those two, leaves the real partners over, and reports a
  move of twelve that nobody made. `rode_along` is tried before exact equality for that reason,
  and the order is load-bearing.
- **Length changes are never reported base by base.** Everything after an insertion is shifted,
  so counting mismatched positions would call a one-base insertion a near-total rewrite.
- Output is capped at eight lines, duplicate lines are dropped (a gene and its CDS share a label
  and say the same thing), and it now reads:

      4361 → 4355 bp (6 shorter)
      tet 6 bp shorter
      39 other feature(s) shifted with the edit, unchanged

### In the app

The Library tab holds two lists behind a `.view-switch`, not an eighth tab — the tab bar only
just fits the pane already. A revision is a **block**, not a table row: the change is a sentence,
and a sentence in a column either wraps into nonsense or pushes the leftmost column off the edge,
the way the construct table first did.

`ori.history.v1` and `ori.author.v1` in `localStorage`, with the same two guards as the library
(`history_ready`, and a failed read that never raises it) and **separate flags**, so one of the
two failing does not silence the other. Capped at `HISTORY_LIMIT` revisions.

The browser's clock is only reachable through an `eval`, so a revision is recorded **now** with
no time and stamped a tick later (`History::stamp_from`); waiting for the clock first would let
two quick changes be recorded out of order. `stamp_from` takes a starting index so that
revisions read from somebody else's file, which are legitimately undated, are not given the time
they were read.

**`add` never overwrites, so there was no way to save an edit.** Writing the browser check found
this: an edited construct went in beside the old one as `name_2`, and the history could never
show an edit at all. The panel now notices that the construct on screen is a changed version of
one the library holds and splits the choice — "Update it in the library" (`library_update`,
which overwrites on purpose) and "Add as a copy" (the old, never-overwriting behaviour). What
makes offering the first one safe is that the version it replaces is kept as a revision.

## Two people, one library

`ori-core/src/sync.rs`. A **team file** is a library and its history in one GenBank file, put
wherever the team already keeps things — a drive, a Dropbox folder, a git repo. Everybody reads
it, merges, writes it back. No server, no account, nothing uploaded. Records carrying the
`ori-rev|` tag are the history and the rest are the library, so one file needs no manifest and
still looks like ordinary plasmid records to any reader. The two older shapes read as the
degenerate cases without being told which they are: a plain library export has no tagged records,
a history export is all of them.

What makes it work rather than merely exist is **convergence** — merging their copy into mine and
mine into theirs must reach the same answer, or the two of us spend the afternoon overwriting
each other. `merge` is a pure function of the two sides, which is what lets the tests state that
property directly. Three rules:

1. **Histories union.** A revision is a thing that happened, and neither side of a shared drive
   is authoritative about what happened. Union loses nothing and is order-independent.
2. **The newer copy of a construct wins, and the history says which is newer.** A library entry
   carries no time — GenBank has nowhere to put one — so a copy is dated by finding the revision
   it *is* (`History::when`). Last-writer-wins, but on a merged, auditable log, and the loser is
   still in the history and restorable. Nothing is destroyed, only de-selected.
3. **When they disagree and neither can be dated, keep both.** An extra construct is a nuisance;
   a silently discarded one is a disaster.

**Deletions are the part file sync usually gets wrong.** Their copy still holds what I deleted,
so a union puts it straight back and it can never be got rid of. A removal is a dated event
(`History::removed_at`), so it is compared like any other: the construct goes if the removal is
newer than the copy, and stays if somebody edited it since. A removal only beats a copy it can be
*shown* to postdate — an undatable copy is kept, because a wrong keep costs a second deletion and
a wrong delete costs work nobody can see has gone.

**The merge records nothing of its own.** "Imported from the team file" would be written by each
side, union into near-duplicates, and grow the history a page every time anybody synced. Only
things people do are events.

### Two things only a generated test was going to find

- **Keeping both cascaded.** Naming the spare copy by counting asks the library what is already
  in it, so each sync made a copy of the last copy and two machines chased each other through
  `pUC19_2_2_2`, `pUC19_2_2_3` for ever. `conflict_name` derives the name from the construct's
  contents instead, with its own LOCUS line left out of the hash — renaming the copy must not
  change the name it would be renamed to, or the second sync renames it again.
- **The generator never reached the hard branch.** Every save it made was dated, so "keep both"
  had not once fired and the test was passing for no reason. It now also reads constructs in
  without recording them ("Add a file…"), which is the one path that produces an undatable copy,
  and the test asserts that each branch was provoked before it asserts anything else.

The property is asserted directly: four people, forty random operations, 59 seeds, then everybody
syncs with everybody and all four files must be **byte-identical** — and one more sync must be
silent, since a sync that keeps finding news in an untouched library is an endless loop on a
watched folder. `merge` leaves the library in **name order** for the same reason: a shared order
is worth more than a personal one when the question is "are we in step?", and nothing in Ori lets
a person arrange a library by hand anyway.

### In the app

`team_sync` and `team_export` (`ori-team.gb`), on the History view. A team file dropped on the
Constructs tab's "Add a file…" is routed to the sync rather than added record by record
(`data_is_a_team_file` sniffs the text, not the filename): adding it would ignore the history
that says which copy is newer and would quietly resurrect everything the other person deleted.

## The desktop app

The same app with `--no-default-features --features desktop`: a native window around WebView2
(Edge's engine, built into Windows 11), with the code running natively rather than as
WebAssembly. Nothing needed changing for it to run — the map, the policy and `document::eval`
all work as they do in a browser. What changes is **where things are kept**.

`ori-app/src/kept.rs` is the one place that knows. It offers `read(slot)` and `write(slot,
text)` for the library, the history and the author's name, and nothing above it mentions
`localStorage` or a path any more:

- **Web:** `localStorage`, exactly as before (`ori.library.v1` and friends).
- **Desktop:** `library.gb`, `history.gb`, `author.txt` in the data folder —
  `%APPDATA%\Ori` on Windows, `~/Library/Application Support/Ori` on a Mac,
  `$XDG_DATA_HOME/ori` elsewhere, or `ORI_DATA_DIR` if that is an absolute path
  (`ori_core::store::data_dir`). The Library tab names the folder and has a "Show the folder"
  button, because seeing `library.gb` sitting in Explorer is what makes "your data is files you
  own" believable.

Both answer `Ok("")` for "nothing kept yet" and `Err` for "couldn't tell", and the
`library_ready` / `history_ready` guards are unchanged on top of that — so on the desktop too,
a file that exists but can't be read (not UTF-8, locked, a folder where the file should be) is
reported and **never written over**. `drive27.py` damages `library.gb` and checks the bytes are
still there after an add.

### The installer

```sh
python tools/build_installer.py      # -> dist/Ori-<version>-x64.msi, and its .sha256
```

It checks the protein model is fetched and pinned, runs `dx bundle --platform desktop --release
--package-types msi` (with `DX_HOME` on D:), holds what the MSI carries to the model's pins
(`fetch_protein_model.py --check-shipped`), and copies the result to `dist/` under the product's
name — dx names its own output after the program file (`OriPlasmid_0.1.0_x64.msi`). `dist/` is
git-ignored.

**MSI**, because biotech and pharma IT deploy through Intune/SCCM, which expect one. Settings are
in `Dioxus.toml` under `[bundle]`. What it installs, read out of its tables (`msilib`, read-only):
per-machine (`ALLUSERS=1`) into `Program Files\Ori`, `ori-plasmid.exe` plus `assets/` with the protein
model — 66 MB, 12 files — a Start Menu shortcut and a desktop shortcut, product "Ori", publisher
"Ori", version 0.1.0, shortcuts named "Ori". The **upgrade code is pinned** in `Dioxus.toml`
(`{B3D402E1-01C0-4B80-AE8A-C6D8775BB13A}`): dx would derive it from the program's file name, which
has changed twice, and a changed upgrade code means a new version installs *beside* the old one
instead of replacing it. Never change it.

Three things that weren't obvious:

- **The program is `ori-plasmid.exe`, and the installer still says "Ori".** dx names the product
  after the binary, PascalCased: the package's `ori-app` made it "OriApp". Naming the binary `ori`
  fixed that and broke something else: **Discord (and similar tools) recognise `ori.exe` as the
  game *Ori and the Blind Forest***, so every launch showed the user as playing it. So the binary
  is `ori-plasmid` (`[[bin]]` in `ori-app/Cargo.toml`; dx's output is `target/dx/ori-plasmid/`),
  and `ori-app/installer/ori.wxs` (dx's own WiX template, copied, with its eight product-name
  slots fixed to "Ori") keeps the product, its folder and its shortcuts named "Ori". Re-copy it
  from a newer dioxus-cli rather than editing it by hand.
- **dx re-processes every file in a folder asset** on a release build: `.js` through esbuild,
  `.json` minified, no way to opt out (`dioxus-cli` `opt/folder.rs`). So transformers.js ships
  as `transformers.min.mjs`, which is copied as it is; the JSON (named by the library, so it
  can't be renamed) ships minified, and `--check-shipped` holds every file to the pins —
  byte-for-byte, or for JSON the same data.
- **Not tested by installing**: installing writes Program Files, the Start Menu and the registry,
  all on C:. The MSI's contents are checked as above; installing it is for the user to do.

Not done: **code signing.** Unsigned, Windows SmartScreen warns on first run, and a managed estate
may refuse it outright. Signing needs a certificate (an OV or EV code-signing certificate, or
Azure Trusted Signing) — a purchase and an identity check, so the user's decision.

### The window

`desktop_config()` in `main.rs`: Ori's title and icon (`ori-app/icons/`, drawn by
`tools/make_icon.py` — the wordmark's ring as a plasmid with one forward feature, in the accent
greens), opening at 1440 × 900 logical px with a 960 × 640 minimum. 1440 is chosen because the map
and the side pane sit side by side only above 1100 px (`main.css`); measured in the real window,
the columns come out 930 + 450. On a screen that can't hold that (`screen_holds_window`, unit
tested: a 1080p laptop at 125% is 1536 × 864 logical), it opens maximised instead. **No menu bar**
on Windows and Linux: Dioxus's default one is macOS-shaped ("Hide Others", "Show All") and its
Edit → Undo undoes inside a text field rather than running Ori's undo; macOS keeps it, because
there the Edit menu is what makes ⌘C/⌘V work in the page. Seen, not assumed: `PrintWindow` of the
real window (Windows won't let a script bring a window to the front for a screen grab).

The map card's hint and its Image / Plain / SVG / PNG controls used to be pinned to the bottom
corners separately, and at 1440 px the controls sat on the end of the hint. They now share one
bottom row (`.map-foot`): the hint takes the room left and wraps; `drive16` measures their boxes at
1700, 1440, 1100 and 820 px and fails on any overlap.

### Nothing replaces unsaved edits without asking

`Ori::replace_then(next, then)`: with nothing unsaved, `then` runs at once, exactly as before;
with unsaved edits it asks (`window.confirm`, which WebView2 shows on the desktop too) and runs
only on yes. Everything that takes the construct off screen goes through it — `load` (the Open
button, a drop, the sample buttons, the desktop Open dialog), `library_open`, `history_restore`,
the assembled plasmid, and `home`. Closing the window has its own guards. Three choices in it:

- **A file is parsed before the question** (`load_from`), so an unreadable file reports its error
  and never asks you to give up edits for nothing.
- **Restore asks before changing anything** — refusing leaves the library untouched as well,
  rather than restoring the library entry under an edited construct that then disagrees with it.
- The question names both constructs ("Open SYNPUC19CV in place of SYNPBR322?"), says "the other
  copy" when the names match, and "Leave X?" for Home.

Older checks that open a file over an edit now meet the question: Playwright dismisses dialogs
nobody handles, so such a check silently keeps the old construct and times out later. `drive21`
did exactly that (its linear-molecule section is an edit); it now answers yes and records that it
was asked.

### Opening a file, and where it came from

On the desktop, "Open file…" is `Ori::open_dialog` → `save::pick_file` (rfd, filters per format,
opens in the last folder used). The point of a native dialog over the browser engine's file
picker is the **path**: a browser only ever hands over a name. `Ori::source` holds the path of
the file on screen; `export` then suggests that file's own stem ("my construct v2.gb", not the
LOCUS name SYNPBR322) and opening a file makes its folder the Save dialog's starting folder.
`Ori::open` clears `source`, so a drop, a sample, a paste or an assembly forgets it. The welcome
screen's promise reads "runs on this computer" on the desktop rather than "in your browser".

### Driving real file dialogs leaves traces on C:

**Don't.** Every file that goes through a Windows common dialog — Save *or* Open — gets a
shortcut in `%APPDATA%\Microsoft\Windows\Recent` and an entry in the registry's dialog MRU, all
on C:. The pywinauto runs that verified the Save dialog left `my edit.gb.lnk` and a folder
shortcut there (left in place: the user's rule forbids deleting on C:), and a before/after check
that only looked at AppData's top level missed them. So the checks now use **scripted answers**
in place of the dialogs (`ori_core::store`):

- `ORI_SAVE_DIR=<dir>` — save straight into a folder (many files at once);
- `ORI_SAVE_ANSWER=cancel` — as if Cancel were pressed; `=suggested` — as if Save were pressed
  on whatever the dialog offered, which is how `drive30` proves the suggestion is right;
- `ORI_OPEN_ANSWER=cancel` or `=<absolute path>` — as if that file were picked.

The real Save dialog was driven once, on 2026-11-18, and behaved as these do; the technique is
recorded under "Saving a file you asked for" in case it is ever needed on a machine without the
rule. The C: check now includes `Recent` and its jump-list folders.

### Closing over unsaved edits

`ori-app/src/closing.rs`, desktop only. A browser tab asks before closing over edits
(`onbeforeunload`, set by `Ori::set_dirty`); a desktop window ignores that, so the ✕ used to drop
an edited construct silently. Dioxus lets a close either **close** or **hide**, and has no
"cancel". But a `use_wry_event_handler` runs *before* Dioxus acts on `CloseRequested`, so:

- nothing unsaved → set `WindowCloses` and let it go;
- unsaved → set `WindowHides`, raise a signal, and a task re-shows the window and asks with
  rfd's message box: **Yes** saves via `Ori::export_then(GenBank, close)`, **No** closes,
  **Cancel** goes back.

`export_then`'s closure runs only on a real save — never on a cancelled Save dialog or a failed
write — which is what makes "Yes, then cancel the Save dialog" leave Ori open and edited instead
of closing with nothing saved. Only the construct on screen can be unsaved: the library and
history are written on every change. The buttons are Yes/No/Cancel with the meaning spelled out
in the question, because custom labels ("Save" / "Don't save") need rfd's
`common-controls-v6` feature and an application manifest — not worth the risk for one dialog.

`drive29.py` closes the window the way its ✕ does (a posted `WM_CLOSE`) and answers the box
with posted `WM_COMMAND`s (`IDYES`/`IDNO`/`IDCANCEL`), in four launches: nothing edited (closes,
never asks), Cancel then No, Yes (the file holds the edit, then the process exits), and Yes with
the Save dialog cancelled (stays open and edited).

### Saving a file you asked for

`ori-app/src/save.rs`. Every Save and Export — `.gb`, `.dna`, FASTA, a selection's FASTA, the
map's SVG and PNG, the library, the team file, the primer sheet — goes through `Ori::offer`,
which calls `save::save` and answers one of three ways, and callers must treat them differently:

- **Saved** — the notice says where (`Downloaded x.gb` on the web, `Saved C:\…\x.gb` on the
  desktop, the full path because the person just chose it). Only now does `on_saved` run, which
  is where Save .gb clears the edited mark.
- **Cancelled** — nothing at all happens. In particular the construct stays *edited*: marking
  edits safe when no file was written is the bug this shape exists to prevent.
- **Failed** — an error naming the file.

On the desktop the dialog is `rfd`'s (already in the tree through dioxus-desktop), modal to
Ori's window (`set_parent`), filtered by `store::file_type`, and opens in the folder the last save
went to. The write is `store::write_export`: the same temp-then-rename as the library, without
the `.bak`, since the dialog has already asked before replacing and a `.bak` beside every export
would be litter. The map export's script hands its bytes back to Rust on the desktop
(`save::KEEP_BYTES`) instead of clicking a download link. Button words follow the platform
(`save::VERB`): "Download primers" on the web, "Save primers" on the desktop, so the web's
browser checks didn't change.

`ORI_SAVE_DIR` (absolute) skips the dialog and saves straight into that folder. It is a seam for
`drive28.py`, never set in normal use.

**Driving the real dialog** (`drive28.py`, part 2) took three wrong turns, all worth knowing:

- **UI Automation does not list a modal dialog as a top-level window.** It is on screen and
  nothing finds it. The Win32 window list does: class `#32770`, owned by Ori's process ID.
- **The file-name box is the Edit with control ID 1001.** There are other Edits (the address
  bar, the search box); the first one found is not reliably the right one.
- **Setting the box's text is not typing into it.** `WM_SETTEXT`, or UI Automation's value,
  changes what the box shows and not what the dialog saves: pressing Save then wrote the
  *suggested* name into the dialog's default folder — an early run left a `SYNPBR322.gb` in
  Documents (found and removed). Keystrokes work, and they are **posted to the box itself**
  (`send_keystrokes`), never sent through the keyboard, so a check running on somebody's
  machine cannot type into whatever window has focus. The check also fails if anything new
  named like its files appears in Documents.

`ori_core::store::write_atomic` is the save, and its contract is the point of it: the new text
goes to `<name>.tmp`, is `sync_all`ed, the current file is *copied* to `<name>.bak`, and the tmp
is renamed over the real one. The real file is never absent and never half-written; a crash at
any step leaves the previous version whole. `.bak` is the previous version, one deep — the thing
to reach for after a save that worked but shouldn't have. Saves happen on every change, not on
exit: `drive27` kills the process rather than closing it, and the files are already right.

Not handled, deliberately for now: **two Ori windows on one data folder** both write whole
files, so the last one to save wins. The team file's merge is the answer for two *people*; two
windows of one person is rarer and wants a lock file when it matters.

## Nothing leaves the machine

`ori-core/src/privacy.rs`. The promise on the welcome screen was true only because no code
happened to break it. Now the browser keeps it: the app puts a `Content-Security-Policy` meta tag
in the head (`App` in `main.rs`), built from `privacy::directives()`, and every host outside the
page's origin is listed in `OUTSIDE_HOSTS` with the reason beside it. **Today that list is
empty** — it held four sources, all for protein scoring (jsDelivr for the runtime, the Hugging
Face hub and the two storage families it redirects downloads to), until the model started
shipping with Ori on 2026-11-18. The page may contact its own origin and nothing else, and
`the_page_contacts_nothing_but_itself` fails if a host comes back without someone deciding it
should. The paragraphs below were written while those four hosts were still there; the
reasoning they give is why a host would be listed rather than silently admitted, and it stands.

What the policy is and isn't — say this to a reviewer rather than letting them assume more:

- **It closes the quiet routes**: `fetch`, XHR, `sendBeacon`, websockets, images, fonts and forms
  aimed at anybody else's server. `form-action`, `object-src` and `base-uri` are `'none'`.
- **It is not an XSS defence.** Dioxus runs `document::eval` through `new Function`, so
  `script-src` needs `'unsafe-eval'`, and Rust writes inline `style` attributes, so `style-src`
  needs `'unsafe-inline'`. It also does nothing about a top-level navigation; no CSP can.
- **It cannot be loosened once in place**, only tightened. That is why the protein hosts are
  admitted from the first frame even though most sessions never turn scoring on, and why "no
  outside request in an ordinary session" is a test, not a policy.
- A meta-tag policy can't carry `frame-ancestors` or `report-uri`. Those need a real header from
  whoever hosts the page — a line for the self-hosting instructions when they exist.

`drive26.py` is the proof, in two halves. A session through the ordinary features (Find, Enzymes,
the walk, SVG and PNG export, `.gb`, `.dna`, the library and its export, a reload) must make no
request off the page's origin and trip no violation — a violation during ordinary use is a
feature the policy broke. Then a fetch, a beacon, an image and a websocket aimed at another host
must each be refused, and none may reach the network. Three things in that test are not what they
look like:

- **`sendBeacon` returns `true` and is blocked afterwards; `new WebSocket` doesn't throw and fails
  later.** Their return values prove nothing. The test counts violations (three `connect-src`, one
  `img-src`) instead.
- **Playwright's `request` event fires before the policy drops a request**, so a blocked image
  still shows up there. "Reached the network" is measured with `context.route`, which only
  requests that got past the renderer ever hit.
- **Listen on the page, not the context.** The context also sees the browser's own download
  bubble (`edge://downloads-hub/...`), dozens of requests that are nothing to do with Ori.

### The write-up a reviewer reads (`SECURITY.md`, 2026-11-23)

The item at the top of "Next steps" that had been deferred past six features, half done: the
security questionnaire, plus the `LICENSE` file the manifest had been claiming for a fortnight
without it existing — which is the kind of thing a buyer's lawyer finds in four seconds.

The thing to understand about this document is **who it is for**. Not a user, and not us: a
reviewer in somebody else's IT or security team who has a questionnaire to fill in and no
interest in plasmids. Most of that questionnaire asks how a service protects data it holds, and
Ori holds none, so the honest answer to two thirds of it is one line — which is a *strength*, and
is wasted unless somebody writes it down in the form the question was asked in. Hence the table
at the top: their question on the left, the answer on the right, and the long sections below only
for the ones that do not dissolve that way.

Three deliberate choices in it:

- **The two limits are stated before anyone asks.** The audit trail's "who" is a name the user
  typed and Ori verifies against nothing, because there is no server to verify it against; and
  there is no identity-provider integration, no tenant, nothing to appear in an application
  inventory. Both are consequences of the no-server shape rather than oversights, and a reviewer
  who finds a limit themselves after being told everything was fine stops believing the rest of
  the document. Saying it first is also the only way to make the trade visible: SSO and signed
  revisions are each the first server Ori would ever need, which would end the property that
  makes the rest of the write-up short.
- **"Do you support SSO" is three questions**, and splitting them is what makes the answer
  useful. Can you control who opens it — yes, with the controls you already run. Can you
  deprovision someone — yes, by revoking folder access, and no account is left holding a copy.
  Can you see it in your IdP's inventory — no, and here is what that would cost.
- **No contact was invented.** The first draft said to report vulnerabilities through the
  repository's GitHub security advisories. There is no GitHub remote: `git remote -v` prints
  nothing. A security document that invents its own reporting channel is the exact failure it
  exists to prevent, so it now says there is no published channel yet, names it as an open item,
  and says to report to whoever handed you the copy.

**The claims are held by a test, because a stale security write-up is worse than none.** A
reviewer cannot tell a stale claim from a false one, and neither can a lawyer.
`privacy::the_write_up_matches_the_code` reads `SECURITY.md` with `include_str!` and checks
three things against the code: the Content-Security-Policy quoted in it is byte-for-byte what
`content_security_policy()` serves; every crate named under `[dependencies]` in
`ori-core/Cargo.toml` appears somewhere in the document, so adding one to the biology forces the
supply-chain section to be rewritten rather than quietly outgrown; and Ori's own source really
contains no `unsafe` block, function or impl, read off disk rather than remembered. Both halves
were proved to bite before being trusted — a wildcard host spliced into the quoted policy, and an
`unsafe impl` appended to `dna.rs` — which is the same rule as everywhere else here: verify the
artifact, not the markup.

One trap in writing that test: it has to spell the keyword out of pieces (`["un", "safe"].concat()`),
because the file the test lives in is one of the files it reads, and the first run failed on its
own assertion message. Which is as it should be — `privacy.rs` is not exempt from the claim it
makes.

What the test cannot check is judgement: whether the limits it admits are still the right limits
to admit. That stays a thing to re-read, not a thing to run.

And the section above this one had drifted exactly the way the test now prevents — it still said
`OUTSIDE_HOSTS` held "four sources, all for protein scoring" five days after the list went
empty. Fixed while writing the document that cites it.

## Writing .dna

**A primer's site is where it anneals, not how long it is.** A cloning primer carries bases that
are not on the template — a restriction site, a Gibson arm, a tag — and sits down by its 3' end
only. `primer::find_annealed_sites(p, primer, min_anneal)` walks back from that end until a base
disagrees and reports the matching run as the footprint, with the leftover 5' bases as `tail`;
`primer::MIN_ANNEAL` is 10, which is SnapGene's own `minContinuousMatchLen`. The `.dna` writer uses
it, so a tailed primer now gets a `<BindingSite>` over the annealed part. Three things it refuses
to do: count a run with a mismatch in it (that is what "continuous" means), claim a site when the
3'-most base doesn't match (a primer that can't prime isn't one), and apply the threshold to a
primer shorter than it — an oligo that matches end to end is simply where it is, and the exact
search used to say so. `drive22.py` has a tailed primer in its fixture and checks, with Biopython,
that the site covers the annealed 20 bases and not the 11-base tail.

`snapgene::to_snapgene(plasmid, primers, &colour)` writes the five packets a SnapGene file opens
with — cookie, sequence, features, primers, notes — and nothing else. The app passes its own
`feature_color`, so a file Ori wrote looks on SnapGene's map the way it looked on Ori's.

What the format makes awkward, and what the code does about it:

- **Text is HTML inside XML, so a literal `<` is escaped twice.** SnapGene stores a rich value as
  `<V text="&lt;html&gt;&lt;body&gt;…"/>`: unescaping the XML exposes HTML, which is unescaped
  again. So `rich()` wraps a value holding `<`, `>` or `&` in `<html><body>`, escapes it, and
  `attr_text()` escapes the result a second time. A plain value is written plain, the way
  SnapGene writes one. The proof that this is SnapGene's own convention and not a guess is its
  `linebreak_in_qualifier_text.dna` fixture, which stores a newline as `&#10;` at the inner level.
  **Biopython will show such a value still escaped** — its `_decode` is one `re.sub` that strips
  tags and decodes nothing — so `&lt;` in `drive22.py`'s biopython block is expected, not a bug.
- **A feature through the origin is a descending range** (`3925-2`), which is Ori's own
  convention already. One that *ends* at the origin is not: `end == 0` is written as `n`, since a
  descending range starting there would claim the whole molecule.
- **No direction is the absence of the attribute**, not `directionality="0"`. That survives a
  `.dna` round trip and still cannot survive a GenBank one.
- **A qualifier given twice is one `<Q>` with two `<V>`s.** The reader used to join repeats with
  a space, which silently merged two `/note`s into one; it now keeps each, which is what makes
  the round trip exact.
- **The sequence packet's flags byte** is bit 0 circular, bit 1 double-stranded. SnapGene also
  has bits for Dam/Dcm/EcoKI methylation; Ori leaves them clear rather than claiming a strain it
  knows nothing about.
- **The name is not in the file.** SnapGene takes it from the filename, so the reader strips a
  trailing `.dna` and the writer stores no name at all.
- **A primer's `location` is 0-based and inclusive**, where a feature's `Segment range` is
  1-based. Writing a primer at a feature's coordinates puts it one base off. This isn't folklore:
  Biopython's reader compensates for exactly it, the three primers in SnapGene's own
  `linebreak_in_qualifier_text.dna` sit on their annealed bases only under this reading, and
  `drive22.py` checks that Biopython lands Ori's primer on the bases it was taken from.
  `binding_sites` writes one element per exact full-length match, through the origin included
  (a descending pair, as a wrapped feature range is).

## Exporting the map

The map carries almost no paint of its own — `main.css` classes, custom properties and the
generated highlight rules do all of it — so a copy of its markup is an unstyled mess, and the
browser's own "save image" can't see an inline SVG at all. The export flattens every element's
computed paint onto a copy and strips the classes.

Three things each produced a plausible, wrong file first, and all three are cheap to reintroduce:

- **Measure the copy, not the original.** Reading the live element and multiplying font sizes by
  the zoom looks equivalent to un-zooming and isn't: `getComputedStyle` reports an inherited font
  size on *every* element, paths included, while only the five `--inv` label classes counter-scale.
  The copy is un-zoomed first (transform cleared, `--inv` back to 1) and simply measured.
- **Stop animations on the copy before measuring.** A copy entering the document starts
  `.map-layer`'s entrance animation over, and that fade begins at opacity 0 — which is what got
  measured and inlined. The file had all 39 paths, correctly filled, and drew nothing, and it
  passed every markup assertion in the test.
- **A CSS background doesn't travel.** SVG doesn't paint `background`, so a rect of the surface
  colour goes in behind everything or the file is transparent and its dark ink vanishes.

**Plain** (the toggle beside SVG/PNG) exports the molecule without what happens to be selected or
searched for. The wedge and the Find marks are real elements and are removed from the copy; the
highlight emphasis is generated CSS keyed on `data-key`, so the keys are stripped *before* the
computed styles are read — after, and the highlight colours are what gets inlined. Default is off,
because what you see is still the least surprising export.

Because of the second one, `drive16.py` renders the exported file and counts pixels that differ
from the background. Byte count proves nothing: a blank 2000x1520 canvas of flat colour compresses
to 64 kB. The real check is that exporting at 150% zoom gives the same ink fraction and colour
count as exporting at 100%.

## Searching

`find::find_dna` reads both strands and runs through the origin; `find::find_protein` reads all
six frames off the DNA with no reference to annotation, which is the point — the sequences where
you most need to find a His tag or an active-site motif are the ones with nothing on them.

- **An `N` in the *sequence* counts as a mismatch, not a wildcard.** Ambiguity codes work in the
  *pattern* (`TATAWAW` is a consensus). In the sequence they are not known to be anything, and
  reporting a match there would be a claim about a base nobody has read. Same rule as
  `enzymes::find_sites`.
- **A palindromic motif is reported once.** Both strands read it identically, so two rows would be
  one fact twice.
- **The protein search doubles a circular sequence and keeps starts in the first copy**, which is
  how a frame reads through the origin and each match is still found exactly once. `X` in the
  query matches any residue and `*` a stop.
- The mismatch budget is capped at 5 and the hit list at 200, both because a pattern allowed to
  miss most of itself matches everywhere.

## Silent sites

**Which enzyme, not which placement** (2026-11-18). The older note here said to rank candidates by
whether the new site would be unique, which is the wrong shape: within one enzyme every candidate
is equally unique, because uniqueness belongs to the molecule, not the placement. The question a
cloner has is *which enzyme can I put here that cuts nowhere else*, and before this it was answered
by clicking down a 52-enzyme dropdown one at a time.

`silent::silent_options(seq, cut_counts, host)` answers it: every enzyme with at least one silent
placement in this gene, paired with how often it already cuts the whole molecule, unique first
(then fewest bases changed, then kindest codon, then name). The details card shows the first six
above the picker — "Cuts nowhere else, so the new site would be unique: AgeI · 1 base …" — each a
button that selects that enzyme. The contrast with the default is the point: EcoRI already cuts
pBR322, and the row offers six that don't.

An enzyme that cuts elsewhere is still offered, just never ahead of one that doesn't: it is a real
placement, and hiding it would be a different lie. Both halves are checked on the molecule rather
than in the ranking — the unit test writes the best offer into pBR322 and counts sites with
`enzymes::find_sites`; `drive15.py` clicks the first suggestion, adds it, and reads the count cell
in the Enzymes tab (AgeI: absent before, `1` at 265 after).

`silent::silent_sites` writes an enzyme's site into a coding sequence by moving the third base of
a codon or two. Three things make an offer honest, and all three are asserted:

- **Every rewritten codon is synonymous** — the whole translation has to come out identical, which
  the pBR322 test checks for every candidate across seven enzymes and both genes.
- **The site is confirmed by `enzymes::find_sites`**, not by the pattern match that proposed it.
- **An ambiguous codon, a part-codon or a stop is left alone**, since "silent" can't be claimed
  there. A site already present isn't an offer either.

What it cannot know is whether the enzyme cuts elsewhere — it sees one coding sequence and nothing
around it — so the card's picker labels every enzyme with its current cut count and says when a
new site wouldn't be unique. NotI (8 bp of pure GC) usually has nowhere to go, and the panel says
so rather than showing an empty table. The budget is three bases: past that you'd synthesise the
fragment instead of ordering a mutagenic primer.

## Sequencing

`sequencing::walk` places forward primers so that every base is read by something;
`sequencing::walk_both` adds a second set facing the other way.

- **Primers already in hand are free coverage.** `walk_with` takes an `Owned` list — the primers
  saved in the file — resolves each through `find_binding_sites`, and seeds the greedy walk's
  `covered` with what they read, so it designs around them. They come back in the set marked
  `SeqPrimer::owned`, the panel labels those rows "have it", and the order sheet leaves them out,
  since a sheet is what to buy. One that doesn't bind exactly once is dropped without comment: two
  sites give a mixed trace, and a primer for a different plasmid in the same file is the normal
  case, not an error. An owned *reverse* primer is real coverage but never forward coverage, so a
  one-direction walk still designs a forward set that reads everything.
- **The reverse half is not a second algorithm.** `walk_both` reverse-complements the molecule,
  runs the *same* greedy walk over it, and mirrors the coordinates back (`flipped` and `mirrored`),
  so the uniqueness check, the dead zone and the reach-the-gap rule can't drift into saying
  different things about the two strands. A half-open range `[a, a+len)` over there is
  `[n-a-len, n-a)` here, because the mirror reverses the direction a range is read in. The primer
  sequence itself is untouched: it is already written 5'→3' on the strand it anneals to.
- **The two sets are designed independently**, each covering the whole molecule, rather than the
  reverse one filling in what the forward one missed. A base read once has not been confirmed,
  however many of its neighbours were.
- **`Walk` reports three states, not two**: `uncovered` (nothing read it), `single_stranded` (one
  trace), and neither (`is_confirmed`). A forward-only walk honestly reports every base as
  single-stranded — that is what it is, not a complaint — so don't "fix" that to zero.
- **A linear molecule can never be confirmed at its ends**, because nothing facing forward reaches
  its first bases and nothing facing back reaches its last. On pBR322 made linear that is 169 bp,
  and the panel says so rather than rounding it off.
- **Coverage being right doesn't make the set right.** `drive21.py` found a walk returning 128
  primers for a 4.4 kb linear molecule — `MAX_PRIMERS` twice over — while reporting its coverage
  exactly. The search for the next gap wrapped past the end onto the first bases, which nothing
  facing forward can reach, so the cursor stepped on and re-placed primers already placed. Every
  per-primer check still passed: each duplicate was a real, uniquely-binding primer. The fix is one
  branch in `forward_primers` (don't wrap when `!p.circular`) and
  `a_linear_walk_has_no_redundant_primers` is the test that would have caught it — it counts the
  set and drops each primer in turn, which the old linear test never did.
- **Reaching the gap is a requirement, not a ranking.** The first version chose each primer by
  melting temperature alone and left 39 bp of pUC19 and 100 bp of pBR322 unread *between*
  consecutive reads — a hole in the middle of the thing being verified. A candidate only counts if
  its reliable read covers the first base not yet read.
- **Uniqueness is a requirement too.** A primer binding twice gives a mixed trace, and a plasmid
  is full of repeats, so each candidate must bind exactly once, forward, with no mismatches.
- **`reads_len` is authoritative, not `reads_start`/`reads_end`.** A read can be as long as the
  whole molecule, and then the start and end coincide and say nothing on their own.
- The 40 bases after a primer aren't readable and the spacing accounts for it; the read length is
  a conservative 800, because an optimistic figure leaves gaps. A linear molecule's first bases
  can't be reached by anything facing forward, and `Walk::uncovered` says so.
- The pBR322 test asserts no primer in the set is redundant: drop any one and part of the molecule
  goes unread.

## Overhangs

A Golden Gate junction is a 4 nt sticky end (3 for SapI), and it is just the first bases of the
downstream fragment. Two junctions with the same one — or with one the reverse complement of the
other — let the fragments assemble in the wrong order; a palindromic one lets a fragment go in
backwards; an all-one-base one ligates badly.

**The thing that makes a fix offerable rather than advice**: the product is the fragments
concatenated, so moving a boundary doesn't change the assembled plasmid at all. The bases either
side of the join simply change hands, and a different four become the sticky end. `shifted()`
re-cuts the two fragments and carries the annotations over, clipping anything that now spans the
join exactly as cutting the region there would have. `suggest_shifts()` walks ±`MAX_SHIFT` bases
and keeps the positions that are clean, nearest first.

Three things worth knowing before changing any of it:

- **`overhang_clash` is the single source of truth.** `design()` builds its Golden Gate warnings
  from it and the panel asks it which junctions to offer a move for, so the warning and the fix
  can't disagree about what counts as a problem. It reads only the overhangs — which is also why
  the search is cheap: overhang *j* is the start of fragment *j+1*, so moving junction *i* changes
  overhang *i* and nothing else.
- **The bar is two bases, not zero.** A candidate has to differ from every other overhang in at
  least two positions, counting each overhang and its reverse complement as the same thing. Pairs
  one base apart are where measured Golden Gate misligation actually lives, so they are flagged
  too, not only exact duplicates. Being well balanced in GC is a tiebreak between clean
  candidates, never a reason to reject one.
- **A shift must not swallow a recognition site.** A site straddling a boundary is internal to
  neither fragment; move the boundary past it and it becomes internal to one, and the assembly
  gets cut apart. `suggest_shifts` counts the sites in both fragments before and after and drops
  any candidate that increases them. `a_shift_is_never_offered_that_swallows_an_enzyme_site`
  pins it.

**When several clash at once, one at a time can be a dead end**, not merely slower: each
junction's best move is blocked by an overhang that is itself about to move. `clean_set` searches
for the whole arrangement — fewest junctions moved first, then least total displacement — and it
is cheap for the same reason the search above is: junction *i*'s overhang is the start of fragment
*i+1*, so the choices are independent. Only the fragment-length floor couples neighbours, two
moving towards each other being able to squeeze the fragment between them, which is why the chosen
set is *built* and then put through `design` and `overhang_clash` rather than trusted.

Two consequences that are correct but surprising. Moving the *last* junction trades bases across
the product's origin, so the assembled sequence comes out rotated — the same circular molecule,
numbered from a different base. And a single fragment can't be shifted at all: there is no
neighbour to trade with, so the only way to change that overhang is to open the vector elsewhere,
which is what `shifted` says rather than failing silently.

## Pasted sequences

A pasted sequence has no file around it, so nothing says where its coding sequence is — and what
people paste into an assembly is usually a gene they have just had synthesised. Everything
coding-aware used to read frames off CDS features alone, which made such a sequence look like a
non-coding stretch where any base is free to change.

That was a real bug, not just a missing nicety. Pasting a 456 bp synthetic gene with one BsaI
site, Ori proposed `124 G→A`, labelled it "outside every feature", and offered it under a
"Domesticate" button — `GGT→AGT`, Gly to Ser, through the first base of a codon. True of the
annotation, false of the DNA.

`domesticate::reading_frames` is the fix: with no CDS annotated, the sequence's own open reading
frames of `MIN_INFERRED_AA` (60) codons or more, on either strand, are read as coding and handed
to the planner as `Feature`s. All three places that built reading frames — `plan_with`,
`proteins`, `residues_at` — go through it, so the silent change, the host ranking and the model's
rescue offers all cover a paste together, rather than one of them lagging.

Things to know:

- **Inference runs only when nothing is annotated.** One real CDS is a statement about the
  sequence, and guessing alongside it would be second-guessing the author.
  `an_annotated_sequence_is_never_second_guessed` pins that.
- **60 codons is the threshold, and it is deliberately low.** The two mistakes aren't the same
  size: a real gene missed is a protein quietly broken by a one-click fix, while a chance ORF only
  makes Ori cautious about bases it could have changed freely, in words the card prints. Chance
  ones are common at this length — `drive8.py`'s insert is 500 random bases and has a 99-codon
  frame on the reverse strand, which it now reports as `ORF 185-481 (reverse)`. Don't read that as
  a bug; read it as the cost. Below the threshold, bare DNA still behaves like bare DNA
  (`a_short_open_reading_frame_is_not_a_gene`).
- **The frames are never written into the user's sequence.** They are labelled `ORF 1-456` (plus
  `(reverse)`), they carry a `/note` saying they aren't annotated, and the card says in words that
  the frame is Ori's own. Nothing invents a gene name, and nothing is exported.
- **The sequence view translates them too, so the strip has something to hang on.** Without this
  a pasted gene had no translation row at all, and "Show which residues are conserved" drew
  nothing whatever — the thing the model is for was invisible on exactly the sequences people
  paste. The lines are drawn in the ORF colour, not the CDS blue, and they are keyed by
  `Sel::Orf`, so the same frame highlights in the map, the ORF list and the strip, and the
  details panel translates it. `seqview::inferred_frames` is the one place that decides.
- **A paste can be a dead end, and then the model works on it too.** Two inferred frames over the
  same bases leave a site with no silent way out, exactly as an overlapping annotation does, and
  the rescue path runs unchanged: `STUCK_PASTE` in `domesticate.rs` is a gene found by search
  where that happens, and `drive13.py` pastes it, turns the model on and applies an offer.

## Protein scoring

**The model ships with Ori** (since 2026-11-18). `ori-app/assets/protein/` holds transformers.js
3.3.3, its ONNX Runtime WebAssembly, and the ESM-2 weights at a fixed revision — fetched once by
`tools/fetch_protein_model.py`, each file pinned to its URL and SHA-256 (the weights' hash checked
against Hugging Face's own LFS record), ~59 MB, git-ignored except the README with the licences
(Apache-2.0, MIT, MIT). It ships as one Dioxus folder asset (`asset!(…, AssetOptions::folder())`)
so the file names the library looks for are kept. `esm.js` points transformers.js at it with
`allowRemoteModels = false` — a missing file is an error, never a quiet download from elsewhere —
and `useBrowserCache = false`, since caching local files would only keep a second 59 MB copy in
the profile. Without the files, the sequence view says "Protein model unavailable", and its
tooltip names the fetch script. The scores are identical to the CDN-loaded ones (S68 0.99,
D129 1.0, G239 0.34).


What it is: ESM-2 (35M parameters) reads a protein and reports, per position, how strongly it
expects the residue that's there. Positions it is sure about are ones evolution has kept fixed —
active sites, folding cores — and are risky to change. Positions it is unsure about tolerate
substitution. On pBR322's *bla* it picks out S68, the SDN loop (S128/D129/N130) and the KSG motif
(K232/G234) as the most constrained residues in the protein, which is exactly beta-lactamase's
catalytic machinery, with nothing told to it but the sequence. `drive9.py` asserts that.

**It is a prior, not a prediction.** It says what is normal across natural proteins, not what will
work in someone's experiment. Keep the wording as flags ("conserved", "variable") and never as
outcomes ("safe", "will work") — `protein.rs` has a test that enforces this on `constraint_word`.

How it fits together:
- `ori-app/assets/esm.js` loads transformers.js and the model from a CDN, runs the forward pass and
  returns, per residue, a constraint score (1 - entropy/log2(20)) and the probability of all 20
  amino acids in `dna::AMINO_ACIDS` order (change the two together). Formatting for display is done
  in Rust, so the numbers cross the boundary once, as numbers. It is an ES module, imported
  dynamically; `env.backends.onnx.wasm.numThreads = 1` because threads would need COOP/COEP headers
  on Ori itself.
- `ori-app/src/protein.rs` owns the state (`Off` / `Loading(pct)` / `Ready` / `Failed`) and the score
  cache, keyed by the protein sequence so scores survive edits elsewhere and are shared by identical
  CDSs. Scoring is queued one protein at a time: a finished pass writes to `scores`, which re-runs
  the effect in `seqview.rs`, which asks for the next one. `masked` is the second, dearer cache,
  by (protein, residue); `Lookup` presents both to `ori-core` as a `Tolerance`, preferring a masked
  value and falling back to the cheap one — which errs conservative, since a visible wild type
  makes substitutions look worse rather than better.
- `seqview::layout` attaches a `StripCell` per codon to each `AaLine`; `SeqRow` draws them.

Costs, measured in Edge on this machine: 37 MB over the wire the first time (33 MB weights + 3 MB
onnxruntime + 1 MB library), then cached by the browser. 2.5 s to be ready, ~0.7 s for a 286 aa
protein and ~0.9 s for 396 aa, single-threaded WASM. WebGPU and threads are both available if that
ever needs to be faster.

### Rescue

`domesticate::plan_with` takes a `Tolerance` — a lookup from (protein, residue index) to the
model's numbers — and attaches to each site it couldn't fix the substitutions that *would* fix it,
ranked. `ori-core` still runs no model and makes no request; the caller brings the numbers, and the
core tests supply them by hand through a closure.

Two things about this were only settled by measuring, and both are easy to undo by accident:

- **Masking inverts the comparison, and that is the point.** `score()` leaves the wild-type residue
  visible and the model mostly predicts it straight back. That is fine for "is this position
  conserved" — it's what the strip shows — but it makes every substitution look worse than it is.
  `masked()` hides the position and re-runs: one forward pass per position, which is only
  affordable because a dead-ended site turns on a handful of them. `Residue.masked` carries which
  reading a number came from, and the card says so.

- **The gate is `MIN_PROBABILITY` + `MIN_ODDS`, not a cap on `constraint`.** The original plan was
  to offer a change only where the distribution is *flat*. Measured against pBR322 that throws away
  the best case there is: with bla's G239 masked, ESM-2 wants alanine at 66% against the glycine
  that's actually there at 1%, and the distribution is correspondingly *concentrated* (0.61). A
  constraint cap rejects exactly the substitution the model most wants to recommend. So the gate
  asks about the residues — is the replacement plausible in absolute terms, and not much worse than
  what's there — and the concentration is reported for the person to weigh.
  `a_confident_model_that_wants_a_different_residue_still_gets_to_say_so` pins this down with those
  real numbers; if it ever starts failing, read it before "fixing" it.

The offers never reach `Plan::seq` or `Plan::changes`. "Domesticate all" cannot apply one because
there is nothing there for it to apply: `Plan::with` takes a single change, deliberately. Keep it
that way — it is the product decision in the feature, and it's enforced by the types rather than by
remembering to.

The ESM tokenizer in transformers.js exposes no `mask_token`/`mask_token_id`, so `masked()` reads
the id out of the vocabulary (a token's id is its index there) and overwrites one id in the
tokenized window rather than writing `<mask>` into the text and hoping the tokenizer recognises it.
That also keeps the rows lined up with the residues one for one, which is the thing that would
otherwise go quietly wrong.

Worth knowing:
- The model fetch is the only outbound request Ori makes. The *sequence* still never leaves the
  machine — only the model comes in. That distinction is the reason this can exist here at all, and
  it's what the button's tooltip says.
- The stop codon gets no block: it isn't a residue. That's why a row's block count can be one short
  of its letter count.
- ESM-2 handles 1024 positions, so proteins over 1000 aa are scored in overlapping windows.
- Scores are keyed by the translation minus its trailing `*`, which is also exactly what gets sent
  to the model.

## How it looks

`ori-app/assets/main.css` is the whole design system; there is no CSS framework and no webfont
(the stacks are system UI, system mono and a system serif, so nothing is fetched at runtime).

The look is deliberately plain: warm paper, dark ink, hairline rules, square-ish corners and a
single deep-green accent. The map is the only place colour belongs, so the chrome around it has
no gradients, no translucency and no shadows except on the tooltip, which is the one thing that
really floats. If you are tempted to add a soft-shadowed card or a gradient button, don't — that
is the house style of every generated dashboard, and it is what this was redesigned away from.

- Everything derives from the tokens at the top: three surface levels, one hairline `--border`,
  and one accent used for primary buttons, the active tab, the selection wedge and links. The
  dark theme redefines the same names under `prefers-color-scheme` (warm charcoal, not blue-
  black), so nothing below the token block mentions a colour twice.
- `color-scheme` and `accent-color` are set on `:root`, which is what makes the native select,
  radios, checkboxes and scrollbars follow the theme.
- Separation comes from 1px rules and the surface steps, not from shadows. `--shadow-xs/sm/md`
  are all `none`; they are kept only so the token names still resolve.
- `--serif` is used for exactly three things: the wordmark, the welcome headline and the details
  heading. It is what keeps the app from reading as a default system-font template. Don't spread
  it into body copy.
- Section headings (`h3`) are ink-coloured with a rule under them, not grey uppercase micro-type.
- Motion is only for things that actually move: the zoom/pan transform, the selection wedge, and
  one fade on the map's first paint. Panels, cards and buttons have no entrance animation and
  don't lift on hover. The frame timing test (`drive.py`) reports zero frames over 33 ms.
- Feature arc colours live in `feature_color()` in `main.rs`, not in the CSS: one hue per role,
  held to a narrow band of lightness and saturation (dusty blue, sage, brick, ochre, taupe, teal,
  plum, slate) so white label text stays readable on all of them. They are muted on purpose —
  the Tailwind-default blue/green/red/amber set they replaced was the loudest thing on screen.
  The ORF grey-violet is repeated in the panel swatch in `panels.rs` — change both together.
- `td.name` is one line with an ellipsis, so list rows are a uniform height. Every long name cell
  carries a `title`, which is where the full text went; keep that up if you add a name column.

## "Edited" means the molecule differs from the saved one

It used to mean *the undo history is at a different depth than when it was saved*, which is the
same thing right up until it isn't: undo once, make some other edit, and the depth matches again
while the molecule does not. Ori then called it saved — the mark cleared, the close guard let the
window go, and the work went with it. Found by `drive35.py` doing exactly that by accident while
checking something else.

`Ori::clean_mark` is now a fingerprint of the molecule that was last loaded or saved (name,
description, topology, sequence, and every feature's kind, label, span, strand and qualifiers —
everything a file carries, and nothing a file doesn't, so the selection and the view are left out).
`refresh_dirty` hashes what is on screen and compares. It cannot drift, it still clears when you
undo back to the loaded state, and it now also clears when you arrive back at the saved molecule by
some *other* route — which the depth version could never do.

The cost is hashing the sequence on every edit, which at plasmid sizes is nothing.

`drive36.py` walks the whole sequence: fresh, edited, saved, undone, a different edit at the same
depth (the step that used to read as saved), and back to the saved molecule again.

## Turning the molecule round

`ori-core/src/orient.rs`. Two things every cloner needs, neither of which is an edit — the same
molecule comes out, written down differently:

- **`rotate(p, at)`** makes some other base number 1. A circular plasmid has no real beginning, so
  two maps of one construct can disagree entirely about coordinates; turning one until a known
  gene starts at 1 is how they are compared and how a construct is written down for somebody else.
  Circular only: a linear molecule already has a first base, and moving it would be cutting and
  rejoining, which *is* an edit.
- **`flip(p)`** reads the other strand as the top one, for a fragment cloned the wrong way round.
  Either topology.

Both move every feature with the sequence, and the test for both is the same: read each feature's
own bases back out of the result. Coordinates are only a claim about those bases, and the awkward
cases — a feature straddling the origin, a feature straddling the *new* origin — are exactly where
a coordinate shift goes wrong quietly. Also checked: a round trip is where you started, the enzymes
cut the same number of times after turning (a site over the old origin is the one that could
vanish), the strands swap on a flip, and a CDS still translates to the same protein.

In the app they are Edit menu entries (`Ori::rotate_to`, `Ori::flip_strands`), both undoable. The
selection is dropped afterwards: it was a range of numbers and those numbers now mean other bases.
`drive35.py` turns pBR322 so that tet starts at 1, saves it, and has Biopython read the file back
— `CDS 0..1191`, sequence starting `ATG`.

## The menu bar

`ori-app/src/menu.rs`: File, Edit, View, Help, written in the page rather than as the operating
system's own menu, so the web version and the desktop app have the same one. (Dioxus's built-in
desktop menu was the opposite — macOS-shaped, and its Edit → Undo undid inside a text field rather
than undoing an edit to the molecule. It is still switched off.)

Every item does something Ori could already do, and an item is disabled only when it genuinely
cannot run: with nothing open, only "Open file…" and the two Help sheets are live, and the rest say
so rather than failing when pressed. The shortcuts printed beside the items are ones that work —
Ctrl+O was added for this, beside the Ctrl+S, Ctrl+Z, Ctrl+Shift+Z and Esc that already existed.
Edit carries undo/redo, copying the selection either way round, selecting the whole molecule,
clearing the selection and flipping the topology; View carries the shape, the reset and the seven
side-pane tabs; Help has the shortcut list and an About that states the version, the licence and
where the data goes.

Three things this turned up, all of them in the writing:

- **A bar of menus has to let one be swapped for its neighbour.** A pointer enters a button before
  it clicks it, so "open on hover when something is already open" and "close on click when this one
  is open" fought: clicking straight from File to Edit opened Edit on the way in and shut it on the
  click. Half the menus looked empty. The two rules now know about each other through `by_hover`.
- **The shade that catches the click-outside must sit below the bar**, or it swallows the click on
  the next title.
- **`ori.reset_view.set(*ori.reset_view.peek() + 1)` aborts the process.** The peek's borrow lives
  to the end of the statement, so the set finds the signal already borrowed — the same trap as the
  `match` on `self.x.write()` in "Gotchas", and it is a hard abort rather than a caught panic. Bind
  the value first.

Asking the map to go back to the whole molecule from outside it is a counter (`Ori::reset_view`)
that the map watches, rather than anything reaching into its zoom and pan.

## Zoom keeps the molecule on screen

**Scrolling into the middle of a ring used to blank the map.** Zoom holds the point under the
pointer still, which is right everywhere except the hole in the middle of a circular map: there is
nothing there to magnify, so past about 4x the ring slid off all four edges at once and left a
cream card with the plasmid's name floating in it. Found by launching the desktop app and
scrolling (the user's first run); reproduced at 605% in the browser.

`Geometry::keep_dna_visible` is the rule, applied wherever the view moves (`zoom_at` and the pan
drag): if the visible box no longer touches the DNA, put the centre of the view on the nearest
point of it — the middle of the ring's band along the direction already being looked at, or the
nearest point of the line. Dead centre has no direction, so it takes the top of the ring, where
base 1 is. While any DNA is visible it does nothing, so the zoomed-out view and ordinary panning
are untouched; and because the anchor afterwards sits on the ring, further scrolling magnifies
that part rather than drifting again.

**And you can drag the molecule itself.** A plain drag on the DNA selects, which is the point of
it — but zoomed in the molecule fills the card and there is no empty space left to take hold of, so
dragging appeared to do nothing at all except make selections. **Alt-drag and middle-drag now pan
from anywhere**, the DNA included (`force_pan` in the mousedown handler; the middle button's
press is `prevent_default`ed, or Windows starts its autoscroll). The hint under the map says so.

The clamp has two manners, because a gesture that is stopped and one that is re-aimed want
different things (`Keep`):

- **`Keep::Edge`, for panning:** the smallest move that keeps the DNA in view, so a drag runs
  into a wall and stays under the pointer. The first version of this re-centred the view on the
  band instead — a teleport mid-drag, which is exactly what "doesn't drag well" feels like.
- **`Keep::Onto`, for zooming:** put the view on the nearest piece of the molecule, since the
  alternative is magnifying empty space.

**A wall needs a margin, and the margin has to be the same number on both sides of the test.**
Stopping the moment the box *touches* the DNA left a sliver too thin to see — the pan check
reported the molecule in view with nothing on screen — so a correction brings a margin of it
properly inside. But keeping "already fine" as a plain *touch* while correcting to a margin made
the view shudder: a step of the drag pushed it out, the next frame shoved it back in further than
the test required, and so on, about 30 map units each way, every frame. That is the rubber band
people feel. One number now does both jobs: `need` is how much of the molecule must be inside, it
decides whether the view is fine, and a correction restores exactly that much, so pushing against
the edge settles dead still. `need` is capped by the band's own thickness and by the size of the
visible box, since a demand that cannot be met is a correction every frame by another route.

**And a drag must be measured from the last pointer position, not from where it began.**
`Drag::Pan` used to carry the origin and the pan it started from, which looks identical until the
view is held at an edge: the overshoot keeps accumulating, so dragging back does nothing until all
of it has been retraced. It now carries the previous position and moves by each step's delta, so
reversing answers on the first step.

### One button puts the plasmid back

**A button of its own** (corner brackets, between the shape toggle and the zoom controls) puts
everything back: the zoom, the position, and the **shape**. A circular molecule drawn as a line is
an override of what the molecule is, and leaving it cut open on screen is not "back to normal", so
a reset has to undo that too. It is dim only when there is nothing left to undo — which includes a
shape override at 100%, a view that wants resetting though the zoom reads normal — and its tooltip
says which case it is ("drawn as it really is"). The zoom percentage still does the same thing when
clicked, and stays the last button in the group because the browser checks read the zoom from it.

**A selection you cannot see is not a selection.** Clicking a gene while zoomed in highlighted it
off the edge of the card: the wedge was drawn, correctly, where nobody could look at it. An effect
on `ori.selection` now brings the middle of what was selected into the view when it is not already
there, keeping the zoom as it is. It moves the view *only* when the selection is outside the middle
four-fifths of the card, which is what keeps a drag-selection on the map from yanking the view out
from under the pointer: what you just dragged over is on screen by definition.

Measured as the share of the wedge's own path that falls inside the map, sampled along it — a
bounding box keeps overlapping the view long after the ink has left it, which is how this looked
fine at first. At 448% on pBR322: tet 0.48, bla 0.72, ROP protein 1.0, and a map drag-selection
moves the view by nothing at all.

**The drag starts sooner.** The travel before a press counts as a pan rather than a click was four
map units, about three pixels; it is two now, about one and a half, which is still more than a
shaky hand and no longer a hesitation at the start of every drag. Nothing is lost either way, since
the whole delta is applied once it counts.

**What was measured and found already well:** the frames during a drag in the desktop app (16.7 ms
median, 16.8 ms worst, none over 33 ms, at 448% with a selection on screen), the steps while
panning at 448% along and across the ring (even, no resistance from the clamp), and whether any
pointer movement is dropped under a fast mouse (none: 201 of 201 seen, and the map ended exactly
where the pointer went). The 220 ms transition on `.zoom-layer` is already turned off while
panning, which is what would otherwise make the map chase the pointer.

**The hint goes away.** It is for the first few seconds of a molecule's life: it fades after five
of them, or the moment the pointer moves over the map, and comes back for the next molecule
opened. It stays in the layout at `opacity: 0` rather than being removed, or the row it shares with
the export controls re-flows and the controls jump sideways. The timer is a `setTimeout` awaited
through `document::eval`, which is the one way to sleep that works in both the browser and the
desktop app.

### The desktop app's mouse events are not the browser's

Every drag fix above passed in a browser while the desktop app could not be dragged by the
molecule at all, and dragging anywhere sent the map flying. Two desktop-only faults, neither of
which any browser check could have seen — the lesson is in `drive33.py`, which drives the real
executable:

- **A leave is reported when the pointer moves onto the map's own children.** `onmouseleave` on the
  `<svg>` fires in the desktop build the moment the pointer is over an arc or a label, and that
  handler ends the drag — so a drag that began on the plasmid was cancelled before it moved. A
  browser only fires leave when the pointer really exits. The handler now compares the event's
  position with the map's box and ignores a "leave" that is still inside it.
- **`get_client_rect` on the mounted element never answers there.** Nothing errors; the future
  simply never resolves, so the cached rect kept its 1x1 starting value, the scale came out at
  0.001, and every pointer pixel was read as a thousand map units — the view slammed into its edge
  the instant it moved. The map is now measured with `document::eval` and `getBoundingClientRect`,
  which the app already relies on elsewhere, and it is re-measured on every press and wheel as well
  as on mount and entry, since the layout settles late and panes open and close.

Events do bubble in the desktop build: a press on a shape reaches the `<svg>` on its own, as a
version of this that put a handler on every arc proved by firing twice.

The ring/line toggle is a **drawing** rather than a glyph: `—` for "show as a straight line" read
as a window's minimise button sitting in the corner of a card. It is now a strand with two blunt
end caps (kept short, or it reads as a capital H) and a circle for the way back.

`drive.py` zooms eight notches at the centre of each view and then pans hard to a corner, and
checks from the drawing's own boxes that some backbone, feature, site or tick is still inside the
map — a blank map is perfectly valid markup, so counting elements proves nothing. It also drags
the molecule by a feature arc three ways (plain, Alt, middle), and checks that a long drag moves
in even steps — a teleport shows up as one step far bigger than the rest — stops short of the
distance asked for, and never changes direction while being held against the edge, which is what
a shudder looks like in the numbers. `drive33.py` asks the same of the desktop app, and also that
the distance panned matches the pointer rather than some multiple of it.

## Restriction cloning

Built 2026-11-19 (`41c0f63` the biology, `05a9ce7` the planner and the panel). The oldest way of
putting a gene into a plasmid and still the commonest, and the one method Ori had no answer for —
Gibson and Golden Gate were built first because they are newer, not because they are used more.

**The rule for joining.** Two cut ends anneal when they expose the same overhang *in the same
direction*. The direction is half the rule and the half that gets forgotten: KpnI leaves a 3′
`GTAC` and Acc65I a 5′ `GTAC` — the same four letters at opposite ends of the strands — and they
will not ligate however alike they read. Acc65I was added to the catalogue so that pair can be
stated rather than described.

**Nothing is special-cased per enzyme.** A junction is built by joining two top strands, and
whether a site survives is answered by looking for it in the product. BamHI into BglII gives
`GGATCT`, which neither cuts, and that falls out of the arithmetic instead of sitting in a table
of compatible pairs somebody has to keep up to date.

**A piece carries both strands**, because they are not the same length: a 5′ overhang at one end
and a 3′ at the other leaves one strand longer by both overhangs. That is what the molecule
really looks like, and a test asserting otherwise first called it a bug.

**Two ends can be compatible one way round and not the other** — a 3-base overhang meeting a
4-base one. So `Plan::product` is the donor's own orientation where that ligation exists and the
other one where it does not, and says which it is rather than claiming a plasmid nobody can
build. `insert_len` is measured from the product for the same reason.

`plans` searches for one enzyme cutting the vector twice or two cutting once each, which also cut
the donor either side of the piece and nowhere inside it, and ranks cloning that can only go in
one way and cannot leave an empty vector first. **The larger of the two vector pieces is taken as
the backbone** — nearly always right, and better written down than silently assumed.

In the panel it is its own section under the donor picker in the Assembly tab, not a third
method beside Gibson and Golden Gate: those stage several fragments and design primers, this
takes one piece and asks which digest carries it.

## Is my construct right?

Built 2026-11-19 (`12c3b24` align, `af7aa08` ab1, `057af78` verify, `ba74867` the UI), after
listing SnapGene's features against Ori's. The gaps were alignment, "validate constructs with
alignments" and Sanger assembly — which are one gap: **Ori could plan a sequencing walk but
never read the traces back.** The edge chosen over merely matching SnapGene: *every editor shows
you an alignment and leaves the judgement to you; Ori gives the answer and the evidence for it.*

**`align.rs`** puts a read where it belongs. Three ordinary things make that harder than
comparing strings, and all three have a test: a read may be of **either strand** and nothing in
the file says which; a plasmid is **circular**, so the template is indexed written twice and a
read through the origin is one stretch rather than two poor halves; and a trace is **dirty at
both ends**, so the alignment is local and those bases are clipped and reported rather than
counted — the difference between "your plasmid is perfect" and "your plasmid has sixty errors".
Seeded on exact 12-mers voting on a diagonal (a seed occurring more than four times votes for
nothing: a plasmid is repeats), then Smith-Waterman over the window. Gaps cost more than
mismatches because in Sanger a substitution is the common fault.

**`ab1.rs`** reads the trace files. The quality scores are the whole point of reading the file:
`good_range` is Mott's trimming, so one bad base inside a good stretch does not cut a read in
two while a run of them does. **Two things only real files could have shown**, both found by
`tools/trace_check.py` comparing against Biopython:

- The **root directory entry is at byte 6, not 26**. Ori's own unit tests passed throughout
  because the test writer and the reader were wrong together. Every real instrument file was
  refused as "damaged" until that script was first run. This is the case for cross-checking
  against a reader that is not ours, in one line.
- **`310.ab1` is 868 real bases with a quality block of nothing but zeros** — an older
  instrument writing the field without filling it in. Believed, that trims the read to nothing
  and calls a good read unusable. An all-zero block is now no scores at all, and `Trace::usable`
  hands back the whole read with `scored()` false.

**`verify.rs`** is the verdict, and it is only ever one of three things:

- **Confirmed** — every base read, nothing disagreeing.
- **Differs** — something disagrees, well enough supported, each difference classified: silent,
  missense (which residue, what to what), nonsense, in-frame indel, or **frameshift**, which is
  the worst at any size and the easiest to miss by eye since everything after it still looks
  like DNA.
- **Incomplete** — nothing disagreed, but not all of it was read. **This is the answer that gets
  skipped and the one that lets a wrong plasmid through.** Silence over a stretch nobody read is
  not agreement, and `drive41.py`'s first case exists to keep Ori from ever calling it confirmed.

**What makes a difference believable** is the care worth having: a single poor base disagreeing
is a miscall far more often than a mutation. Confident means two reads independently say it, or
one says it at `CONFIDENT_Q` (30). Everything else is still shown — hiding it would be worse —
but cannot turn the verdict. Tested both ways: a Q9 disagreement leaves a construct confirmed,
and two reads at Q22 are believed where one would not be.

A reverse read's scores must be walked in the same direction as its bases
(`Aligned::oriented_span`). Getting that wrong reads the quality backwards and still produces
differences, so it would have looked like it worked.

In the app: a **Design / Verify switch inside the Primers tab**, not an eighth tab — the bar
only just fits seven. `tools/e2e/mkab1.py` writes the .ab1 fixtures (validated by Biopython with
`--check`); a real instrument writes the calls twice, under `.1` and `.2`, and a pString's
element count is its length in bytes.

### The record (`record.rs`, `d11b63d`)

The verdict as a file to keep. Three things separate a record from a note, and they are the
whole design:

- **It names exactly what was checked** — a fingerprint of the sequence itself and of every
  read, because names get reused and edited. `dna::fingerprint` is shared with `sync`'s
  conflict naming so the two digests cannot drift apart.
- **It states the rule it judged by**, in every record, rather than in a manual somebody has to
  find.
- **It says what it does not know**: every unread stretch written out by position, never implied
  by a percentage. A printout that quietly rounds 94% up to "confirmed" is how a wrong plasmid
  gets into a freezer with paperwork attached.

It also says, in as many words, that it is **not signed** — "checked by" is a typed name — which
is the same honesty the version history takes about its own "who". Plain text, and the same
inputs always give the same bytes, so it diffs against last month's; the test that pins that
also caught trailing spaces on every padded row.

### The peaks (`ab1::Chroma`, `502a0c0`)

Clicking a difference draws the trace around that base from each witnessing read. It decides
nothing — the traces are kept *beside* the reads in the panel, never inside `verify::Read`, so
nothing in `verify` can reach them. A picture like this is worse than none if it draws the right
peaks under the wrong letters, and there are three ways to do that, all closed:

- the dye order comes from **`FWO_`**, never assumed (the fixtures say `GATC`);
- a **peak list that does not match the calls is refused** rather than drawn out of step;
- **`verify::base_at`** does the walk from a plasmid position to a peak — a trim, an alignment
  and, for a reverse read, two reversals — and its test checks the answer *against the DNA*,
  not against the arithmetic.

`drive43.py` reads the letters back out of the SVG and compares them with the sequence the
traces were made from, forward and reverse, so a drawing that is merely present cannot pass.

### The check goes into the history (`28cc5d5`, `e770890`)

The verdict says what is true today; the history says when anybody last looked, which is a
different question with a different reader. `Verb::Checked` and `History::record_check` put the
check on the construct's own timeline, beside the edits that made it.

**It always records**, unlike `History::record`, which says nothing when the molecule has not
changed. That is the right rule for an edit and the wrong one here: the point of a check is that
the molecule did *not* change, and a second check next month is a second event even though it
says the same thing. Collapsing them loses the date, which is the thing an auditor asks for.

`Verdict::history_note` writes the entry and it is short on purpose — the full account is the
record file. `verify::note_confirms` reads it back, and the two live together with one test
across every verdict, because a tick in the library saying "verified" over a note saying
"differs" would be the worst single thing on the screen.

`History::last_check` finds the latest *check*, not the latest revision: a construct edited after
a check has still been checked, and whether the edit makes the check stale is the reader's
judgement — both dates are on screen.

The library marks each construct with a tick, or with a mark that it was looked at and did not
pass. Not a column of its own: measured, the table already reaches within 16px of the side pane.

### Is this the same construct? (`compare.rs`, `408c1dc`)

Two sequences land on somebody's desk: the map they designed, and a file back from a vendor, a
collaborator, or a folder nobody remembers. SnapGene's framing is "align these two sequences" — a
picture to squint at. Ori's is a verdict.

The verdict worth building the module for is the one a diff cannot give. **A circular plasmid has
no first base**, so every tool, vendor and colleague picks a different one, and a comparison that
calls that three thousand differences has answered a question nobody asked. `compare` settles
which way round and from where *before* a single difference means anything, and says "the same
molecule, written from a different start point (1,200 bases round)", or "read on the other
strand".

**The trap, and it is a good one.** Finding where the other sequence starts is a vote of its
anchors, and the most popular diagonal is *not* the answer. A construct with 30 bases dropped out
of the middle sits on two diagonals at once — both real, both well supported — and taking the
bigger one rotates the molecule by 30 bases for no reason, so the deletion then appears twice,
once at each end, instead of once where it is. The answer is the diagonal the other sequence
*starts* on, because that is the only thing "written from a different start point" can mean:
of the diagonals with real support, the one reaching furthest back towards the other sequence's
first base wins. The generated-sequence tests all passed before this was fixed; the dropped-stretch
test is what caught it.

What it refuses to do:

- **Guess at two sequences with little in common.** Below `SAME_ENOUGH` (a quarter) of the shorter
  one placed, the answer is "not comparable" and there is no list — a thousand differences would
  read as though Ori had understood something.
- **Spell out a difference bigger than `MAX_SPELL` (400 bases).** A kilobase swapped for a
  different kilobase is one event; listing it base by base would hide it.
- **Rotate a linear molecule to make the answer tidier.** A circle's start point is a drawing
  convention. A linear molecule's ends are real.
- **Let a repeat place anything.** Only 14-mers unique in the molecule anchor it, because a word
  appearing twice would place the other sequence in two places at once.

Whole-plasmid dynamic programming is tens of millions of cells and would stall the page, so the
walk is anchor to anchor and exact alignment is spent only on the regions that disagree. What each
difference does to a protein is decided by `verify::classify` — the same code the sequencing check
uses, so the two screens can never disagree about a missense.

In the app it is a third view in the Primers tab beside Verify: the same question asked of a
different kind of evidence. It takes a file or another construct from the library, and every
difference's position is clickable, because a difference nobody can go and look at is a number on
a screen.

Five of the unit tests run against the real `pBR322.gb` rather than a generated sequence, since
anchor uniqueness is exactly the assumption a made-up sequence does not test.

### Then what is it? (`compare::identify`, `verify::whose`, `e38354c`, `1530e2e`)

"It differs from your design" is the least useful place for a check to stop. The commonest reason
a construct is not what its label says is that **it is something else on the same bench** — a tube
picked up in the wrong order, a plate column read off by one, a glycerol stock named by somebody
who left. The team's whole library is a file Ori already has, so the follow-up question is
answerable in the same second the bad news arrives, and that turns a wasted plate into a
five-minute correction.

Two entry points, one idea. `compare::identify` runs the comparison against every construct kept;
`verify::whose` places the *reads* on every construct kept. Both rank what they find and both
**list only what they would stand behind**: a ranked list with a wrong answer at the top of it is
worse than no list, and sending somebody to relabel a tube on a guess is worse than saying
nothing. `whose` takes its floor from the caller (the panel passes a tenth) because the right
floor depends on what was sequenced — one primer walk covers a fraction of a plasmid on purpose.

**Offered from any bad verdict, not just the hopeless one.** Reads taken off pUC19 and checked
against pBR322 do *not* come back as "nothing placed": the two share bla and an origin, so some
reads genuinely land. A wrong tube that shares a backbone looks exactly like a construct that has
gone wrong, which is precisely when somebody needs to be asked the other question. The unit test
is what settled that, not a guess about the UI.

**And driving it found a judgement that was plainly wrong.** pUC19 compared against pBR322 came
back as "a version of it, with a protein changed" — and that is exactly the sentence somebody
comparing two plasmids is hoping to read. `Relation::Related` now sits between "a version of" and
"not comparable": below `A_VERSION` (three quarters of the shorter sequence placed) Ori will not
claim a lineage it cannot see, though it still lists what the two have in common, which is the
useful part of that answer.

That case also exposed a weakness in `place`. "The diagonal reaching furthest back" is right for a
deletion and wrong for two plasmids sharing scattered stretches, where a handful of anchors from a
common resistance gene won on being early and the whole rest of the molecule was then compared
against the wrong frame. Earliest now only chooses among diagonals carrying **at least half the
best support** — which both halves of a deleted molecule comfortably do, and a lone shared gene
does not.

### A comparison somebody can file (`record::comparison`, `a7e61f6`)

A verdict on a screen settles an argument today; the file is what a team shows somebody else. The
comparison record is built like the sequencing record and has one trap the sequencing record does
not: **its verdict is usually the good news.** "The same molecule" is what gets filed, forwarded
and relied on, which makes it the record most likely to be read by somebody who was not there.

So three things are in every one of them:

- **Both sequences are fingerprinted, not merely named.** "pBR322 is the same molecule as pBR322"
  is a sentence about two files, and six months later only the fingerprints say which two. Two
  files with the same name is the normal case, not the odd one.
- **The rotation and the strand are recorded as what Ori had to do**, under their own heading, so
  a reader who does not know a circle has no first base can still weigh the rest.
- **It says what a comparison is not.** Two files agreeing says nothing about what is in the tube;
  only sequencing the DNA itself can say that. That sentence is in the record rather than in a
  manual.

Two things only showed up by printing a record and reading it, which is the whole argument for
rendering the artifact rather than checking the markup:

- **4,360 of 4,361 bases placed was being printed as 100%** — exactly the rounding the sequencing
  record was written to refuse. It now prints `99.9%` rather than a round number it has not
  reached, because one unexamined base is how a wrong plasmid gets signed off.
- **The position given for the other sequence was a position in Ori's reading frame, not in the
  file somebody would open.** Ori may have reversed that file and started part-way through, so
  base 1,901 in the answer was base 2,001 in the vendor's own file. `Comparison::in_file` maps it
  back, and `Comparison` now carries `other_start` to make that possible. It matters exactly once
  — when somebody opens the file they were sent and goes looking — and that is the moment the
  whole answer is being checked.

### Which colony should I pick? (`colonies.rs`, `d3fee53`)

The plate is the shape the work really has. Nobody sequences *a* construct: they pick eight
colonies, miniprep them, send two reads each, and on Monday they have sixteen trace files and a
decision. Every tool on the market verifies one of those colonies beautifully, one at a time, and
leaves the decision — which is the whole job — on the bench.

The module is `verify` run once per colony. Everything it adds is in the two places this is easy
to get wrong.

**Ranking colonies is a judgement, and a careless one picks the colony nobody sequenced.** A
colony with one read covering a fifth of the plasmid has nothing wrong with it because there is
almost nothing there to be wrong. The order is stated in the code and held by a test:
confirmed, then silent changes only, then clean-so-far, then broken, then not-this-construct —
and a colony read right through with a silent change outranks a half-read clean one deliberately,
because its protein is the designed protein and its sequence is known. A half-read colony that
reaches the top is told it is there by default: *"an unread stretch is not agreement."*

**"None of them" is a real answer.** When every colony is broken the top of the ranked list is
still a bad clone, and a tool that quietly presents it as the pick has sent somebody to grow the
wrong thing for a week. `advice` names a colony only when there is one worth naming.

Grouping is by file name — everything before the last underscore or dash — which fits `A1_T7.ab1`,
`colony3-M13R.ab1` and `clone_7_seqF.ab1`, and will not fit every bench. So the rule is **printed
beside the answer**, and there is a button to pool the reads and check them as one tube. The one
thing worse than grouping wrongly is grouping wrongly where nobody can see it.

In the app it is not a new view: it appears in Verify when the names say there is more than one
colony, *instead of* the pooled verdict, because sixteen files off eight colonies pooled into one
verdict is not a cautious answer but a meaningless one. Clicking a colony opens the ordinary
evidence screen for that colony's reads alone, chromatograms and all.

A fixture caught something worth keeping: **base 300 of pBR322 is a wobble position.** The first
version of the "every colony is broken" test changed bases 100, 200 and 300 and assumed all three
broke a protein; one of them was silent, and the test failed for the right reason. The fixtures
now *ask* for a breaking or a silent change rather than assuming one.

**No longer open here:** Sanger *assembly* is built — see the section below. The reasoning that
had kept it off the list was sound for the verification case and wrong about a different one.

## Several constructs open at once (`tabs.rs`, 2026-11-30)

A cloning job is rarely one molecule — the vector, the donor the insert comes out of, the thing
being built — and Ori held one at a time, asking before replacing it. The ordinary case was a
journey through the start screen and back.

**The shape of this is deliberately not a refactor.** A document in Ori is not one value: it is
the molecule, the selection, the undo and redo stacks, what counts as saved, the file it came
from, the primers that came with it, and the searches in the side panel — thirteen signals.
Threading a document handle through `map.rs`, `seqview.rs`, `panels.rs`, `details.rs` and
`menu.rs` would have touched nearly every file in the app and changed what every one of them
reads, for no behaviour anybody asked for.

So the signals those files read stay exactly as they are and go on meaning *the document on
screen*. What is new is a **shelf** — the other open documents, suspended. Switching copies the
live signals into the shelf and the chosen entry back out, and every component carries on
reading `ori.plasmid` knowing nothing about tabs. `stash` and `adopt` are deliberately mirror
images, and have to stay so: **a field added to one and forgotten in the other is work that
disappears when somebody changes tab**, silently, which is why the browser check switches away
and back and then asserts the undo history still works rather than asserting the name in the
strip.

The invariant that makes it safe: `docs[current]` is **written, never read, while that tab is
live**. It holds a snapshot from the last switch, so the strip takes the live tab's name and its
edited mark from the signals; every switch stashes before it restores, so the stale copy is
overwritten before anything could read it.

Not per-document, and deliberately: the library, the history, the staged assembly fragments, the
chosen host and the view preferences. A library that changed when you switched tabs would not be
a library, and fragments surviving a change of molecule is the entire point of staging them.

**Opening still replaces; `+` opens beside.** Every existing route — the Open button, a drop, a
sample, the library, Restore — keeps replacing the construct on screen and keeps asking first,
so none of the guards `drive31` holds Ori to changed. The new `+` beside Open replaces nothing,
so it asks nothing. It is in the toolbar rather than on the tab strip because the strip only
appears once there are two constructs, and the way to get a second one cannot be behind having
one.

### Unsaved work was the whole risk, and it had two bugs

`onbeforeunload` and the desktop close guard both read `dirty`, which is only about the document
on screen. **An edit in a tab nobody was looking at left the window free to close without a
word** — the same amount of lost work as the visible case, which is why `Ori::any_dirty` exists
and both guards now ask it. On the desktop the guard also *goes to* the unsaved tab rather than
asking about the molecule on screen, and saving closes the window only when nothing unsaved is
left anywhere.

The second was found by the browser check on its first run: closing an edited tab that was **not
the one on screen** left the browser still warning about work that no longer existed, because
the guard is derived state and nothing on that path recomputed it. The fix is one line in
`drop_tab`, and it immediately found a third thing — `set_dirty(*self.dirty.peek())` keeps the
read borrow alive across the write to the same signal, which panics in the browser and is
invisible to every unit test. Read into a binding first.

`drive63.py` is written around the losing-work cases rather than around the strip: an edit in one
tab not touching the other, surviving a round trip with its undo history, the background-tab
guard, refusing and accepting a close, and a clean tab closing without a question.

## Nine starter samples, and the one that opens bare (2026-11-30)

The start screen offered two plasmids, both of them 1980s cloning vectors, and `?sample=` knew
about the same two. There are five now, chosen as five *different jobs* rather than five famous
names: `pUC19` (cloning), `pBR322` (the classic backbone), `pGEX-4T-1` (bacterial expression as
a GST fusion), `pTS2-mCherry` (mammalian expression) and `pLKO.1-puro` (lentiviral shRNA
knockdown). Somebody trying Ori should be able to open something shaped like their own work
without going to find a file, and a tool that only ever demonstrates itself on pUC19 looks like
a tool for teaching — which is not who Ori is for.

They are real NCBI records by accession, the same provenance rule as `tools/refs`. The Gateway
vectors in that folder are deliberately **not** offered: they are a supplier's product records
kept to test a reader against, and shipping them to users is a different act.

**Three more, later the same day, after using the app rather than reading it.** `pACYC184`
(X06403, already on disk in `tools/refs`), `p316-IRES-GFP` (MG833229) and `M13KO7` (QB223662),
chosen the same way: a job the other five do not cover, and enough on the map to be worth
opening. pACYC184 is the one that only makes sense now that two constructs can be open at once —
its p15A origin does not compete with the ColE1 origin every other sample carries, which is a
fact about a *pair* of plasmids and invisible on any single map. p316-IRES-GFP is a different
host (URA3 to select on, a TDH3 promoter). M13KO7 is not a plasmid at all but the helper phage
behind phage display, and it has the densest map of the eight: ten phage genes end to end, with
gene III running through the origin — the case `map.rs` splits and draws one arrow for.

**A ninth: CRISPR, after looking at the licences (same day).** The obvious additions for an
industry user were pET-28a(+), pcDNA3.1(+), a CRISPR vector and an AAV transfer vector, and
the first pass said GenBank has none of them — it carries *constructs* built in those
backbones (`pET-28a-ZaTdT12`), not the empty vectors, and the one deposited pcDNA3.1(+) record
(MN996867) has a single feature, which is the blank-pUC19 problem again.

The obvious place that does have them is Addgene, so its terms were read rather than assumed.
They say Content "may not be reproduced, duplicated, copied, sold, resold, or otherwise
exploited for any commercial purpose" and may be used "for your informational, noncommercial
purposes". Ori is MIT, and MIT permits commercial use — so bundling Addgene's files would hand
every downstream user a permission Addgene has not given. **Not a legal opinion and not a
close call: a non-commercial source does not go into an MIT repository.** NCBI, by contrast,
places no restrictions on the use or distribution of GenBank data, which is why every sample
here comes from there.

So the sweep was widened instead: six more queries across T7/His, AAV ITRs, Cas9, Tet
regulation, baculovirus and shuttle vectors, ranked the same way. Ninety-eight records cleared
six named parts and the best fit for the gap was `pCamH-UC9v3` (LC906467) — SpCas9, an AtU6-26
promoter, an sgRNA scaffold, a 35S promoter, hygromycin and both T-DNA borders, every part of
the job labelled. It is a plant binary vector rather than the mammalian one most people
picture, and that is the honest state of what an unrestricted database holds.

**Still missing, and the reason is the licence and not the search:** an empty pET-28a(+), an
empty pcDNA3.1(+), and an AAV transfer plasmid — exactly one annotated ITR-bearing circular
record turned up in forty, and it was not an AAV vector. Same wall as the parts catalogue in
SECURITY.md: the data exists, and not under terms this repository can pass on.

**The test written for this found something that had been true since the first commit: the
`pUC19` button opens a blank map.** Its record (L09137) is deposited with nothing but a `source`
line, so the most famous plasmid in biology is the one Ori shows least of — and `drive20` had
even written the fact down in a comment, as a convenience for a test, without anybody asking
what it looked like to a user. There is a second pUC19 in `samples/` with annotations
(`pUC19_M77789.gb`, used by the tests), but it is the **reverse complement** of L09137, rotated
— the same molecule written the other way round, which is exactly the thing `compare.rs` exists
to report — so swapping it in would quietly change the numbering everybody quotes pUC19
positions in. It stays as deposited, and **the button now says the record is unannotated**. A
blank map nobody warned you about looks like a bug; a blank map you were told about is the
honest state of a public record, and the one place Ori shows what it looks like with nothing to
go on.

`pEGFP-N1` was the obvious mammalian choice and was dropped after looking at it: three
annotations, a map nearly as bare as pUC19's. `pTS2-mCherry` carries fourteen. A sample is there
to be looked at, so it was chosen by counting what appears on screen rather than by how
well-known the name is.

The samples live in one table (`SAMPLES` in `main.rs`) that the start screen, the shareable link
and the test all read, because a list the start screen offers and a list `?sample=` understands
are two lists, and two lists drift. Both builds read that one table, so a sample added for the
browser is in the desktop app in the same commit. `drive62.py` opens every one through its real button, counts
the named parts on screen, and checks the link resolves for each.

**And then tabs made it matter (same day).** This section ended, for about an hour, with a
paragraph saying a sample's header shows the name in its record — `pTS2-mCherry` as `PZ747461`,
`pGEX-4T-1` as `XXU13853` — and that this was left alone on principle: Ori does not rename what
it opens. Opening two constructs side by side settled it. The tab strip offered a choice between
`XXU13853` and `SYNPUC19CV`, neither of which anybody had clicked on, and a label you have to
decode is not a label. So `Ori::load_sample` names a bundled sample after the button that opened
it.

The principle survives intact, because it was never about the bundled samples: **a file somebody
opens is still called what their file calls it.** Only the five constructs Ori ships, and only
because Ori is the one that named them on screen in the first place. The records themselves are
untouched — DEFINITION and ACCESSION still say exactly which deposit this is, and the renaming
is one line in the app, not an edit to a public record.

Worth noticing how it was found: four browser checks and 31 app tests opened those samples every
run, and not one of them minded, because they had all been written against whatever the name
happened to be. It took *looking at the screen* with two tabs on it. The same lesson as the blank
pUC19 map above, a few hours later and from the opposite direction — there, a comment recorded
the wart; here, every test agreed with it.

The cost of the fix was ten browser checks that had pinned the LOCUS names, which is the honest
price of a name appearing in save filenames and dialogue text. One of them earned its keep:
`drive30` had been asserting *"Replace pBR322 with the other copy?"*, the wording Ori uses when
the two names match, and the rename pushed it onto the branch that names both the incoming file
and what it would replace. The better message, which the check had been papering over.

## What an afternoon of actually using it found (2026-11-30)

Three features shipped that day and the checks were green, so the next thing was to open the
app and work in it — every panel, several constructs, the edges tabs had just created. Most of
what looked wrong was the driving, not the app: clicking a feature arc "failed" because
Playwright aims at the centre of an arc's bounding box, which is the empty middle of the
circle; the digest chips are `<button>`s and the method toggle is a radio, so selectors that
asked for the wrong role found nothing; and Golden Gate looked identical to Gibson until the
radio was actually clicked, at which point it emitted `TTGGTCTCA…` BsaI tails where Gibson
emits 25 nt homology arms. **Four "bugs", all mine.** Worth writing down because the pattern
repeats: an automated driver that cannot reach a control reports the same thing as a control
that does not work, and only looking at the screenshot tells you which you have.

What was real:

**The same file could be opened twice, into two tabs.** Same label, same molecule, same
suggested filename, and on the desktop the same remembered path — so saving both meant one
silently overwrote the other's work, which is exactly what the tabs module exists to prevent.
`Ori::already_open` now matches on name *and* bases: opening it again shows the tab that has
it and says so. It deliberately does **not** match on the file path, which the browser never
tells us, and an edited tab no longer matches its own file, which is right — the thing on
screen and the thing on disk have become two molecules and both are worth having.

**Ctrl+F did nothing.** (The first version of this paragraph said *no* shortcut worked, which
was wrong — Ctrl+O, Ctrl+S, Ctrl+Z, Ctrl+Y and Escape were there all along. The probe pressed
Ctrl+Z with nothing to undo and read the absence of a change as an absence of a binding. A
check that cannot tell "nothing to do" from "nothing bound" is the same mistake as the four
above.) Fixed below.

**Joining sequencing reads was only reachable from the start screen**, and getting there closed
every open construct. Before tabs that cost one molecule; after tabs it could cost five. Fixed
below.

## The keys people arrive with (2026-11-30)

Ctrl+O, Ctrl+S, Ctrl+Z, Ctrl+Shift+Z, Ctrl+Y and Escape already worked. Added: **Ctrl+F**
(show Find and put the cursor in its box), **Ctrl+A** (select the whole molecule — as a region,
so the details card, Copy and "add as a fragment" all work on it the way they do for anything
selected by hand), **Ctrl+C** (copy the selected bases, 5′→3′ on their own strand) and
**Alt+1…9** (show that construct).

Three decisions inside that:

**Ctrl+W and Ctrl+Tab are deliberately not bound.** A browser takes both before the page sees
them and `preventDefault` does not stop it, so binding them would work in the desktop window
and close somebody's browser tab on the web — the one place where losing the window loses
every open construct at once. Alt+1…9 is the tab switch instead; no browser claims it on
Windows or Linux.

**Ctrl+C yields to the page.** If anything is highlighted as text, the key does what it always
does and Ori stays out of it. Only with nothing highlighted does it mean "copy the selection on
the map", which is the only reading left.

**Typing is not shortcut territory, except for Escape and Ctrl+F.** Ctrl+A in the paste box
selects the text in the box. Escape leaves the field (and clears the selection), because a
field you cannot get out of with Escape is a trap. Ctrl+F is let through because the box it
focuses may be the one you are already in.

The Help ▸ Keyboard shortcuts sheet lists all of them, and `drive64.py` drives every one.

## A contig arrives like a file (2026-11-30)

Joining reads opened the contig *over* whatever was on screen, through the start screen, which
is where the feature was reachable from. With tabs that meant giving up every open construct to
assemble a tube. `join_reads` now calls `open_beside`, and the hidden file input lives in the
shell rather than only on the welcome screen so **File ▸ Join sequencing reads…** can reach it
from anywhere.

Nothing else changed: the contig is still named after the colony its own reads came from, still
opens marked as edited because nothing has saved it, and still carries its weaknesses as
annotations. It simply arrives the way a file arrives — beside what is there, asking nothing.

## Reads with nothing to check them against (`contig.rs`, 2026-11-30)

Everything above answers *"is this the construct I designed?"*, and that is the better question
whenever there is a design, because it can be answered with a verdict. This is the case where
there is not one: a plasmid somebody sent in a tube, a stock with no file, an insert whose
paperwork is lost. The reads are all there is, so the sequence has to come out of them agreeing
with each other. That is why this file said for ten days that assembly was a means to a question
Ori already answers — true of verification, and it quietly assumed every user arrives with a
file.

**It is the only thing in Ori whose output is not a verdict**, so the honesty had to be built
differently. A contig is a claim nothing independent has checked, and on screen it looks exactly
like a deposited sequence — same map, same translations, same digest, same primers designed off
it. Everything that makes it weaker is therefore carried on the result and then *onto the
molecule*:

- **Depth is per base.** `Contig::read_once` counts the bases one read reached, and they become
  `read once` features, so the stretches worth re-reading are on the map rather than in a panel.
- **Disagreements are kept, not voted away.** The majority wins the base — a contig needs a base
  — and the loser is reported with how many reads said it and at what quality, as a one-base
  `variation` feature labelled `G/A`. A heterozygous position, a mixed culture and a miscall all
  look identical here, and Ori says which it is by not pretending to know.
- **Reads that join nothing are named**, in the same sentence as the answer.
- **Gaps are not bridged.** Reads that do not overlap give more than one contig, and the count is
  the answer: two contigs means a stretch nobody read, and joining them in the order they came
  out of the aligner would invent it.

The overlap engine is `align.rs`, the same local alignment that places a read on a plasmid, so
the strand is decided by trying both and the dirty ends are clipped rather than counted as
errors — and none of that can drift from what verification does with the same read. The walk is
greedy, seeded on the longest read; when the contig stops growing, every member is **re-aligned
to the finished contig** before anything votes. That costs one alignment per read and removes the
whole class of bug where a coordinate was right when it was written down and wrong by the time it
was read.

### What it refuses to do

- **It never closes a circle.** Overlapping sequence at both ends of a contig is what a plasmid
  looks like and also what a direct repeat looks like, and the reads do not say which.
- **It does not resolve a repeat longer than a read.** Nothing can — the information is not in
  the reads. This is the reason a contig should still be verified against a design once there is
  one.
- **It does not merge an indel.** Where one read has a base its neighbours do not, the contig
  keeps the length it was seeded with and the read's insertion is counted on `Placed::indels`.
  Shifting every coordinate downstream on the word of one read is how a single miscall becomes a
  frameshift in somebody's gene.

### The guard that proved nothing, found the way it was found last time

`MIN_OVERLAP` and `MIN_IDENTITY` are what stop two reads being welded together on a coincidence.
Deleting both of them left **all eight tests passing**: in every case the aligner had already
refused the read by itself, so nothing in the file was actually exercising the floor. This is the
same lesson as `ligate::End::joins` a day earlier — *a test written about a convenient example
proves nothing about the rule* — and it was found the same way, by breaking the code on purpose
to see which test complained.

Its replacement is a read that the aligner **does** place and Ori must refuse anyway: twenty-five
bases of the molecule followed by three hundred of something else, which is what a chimera, a
mispriming, or a read whose good stretch barely clips the end looks like. The test asserts the
alignment really happened (`covered() < MIN_OVERLAP`, `identity() > 0.9`) before asserting the
refusal, so it cannot decay into proving nothing again. The other two mutations — using every
read forward, and dropping the dissent — each fail two tests and one test respectively.

### Two bugs a random sweep found that no written test would have

Every test above is a case somebody thought of, so a sweep was added that assembles **forty
piles of reads nobody chose** — random starts, random lengths, either way round, off a real
plasmid — and asserts the one claim that must never break: every base of every contig is a base
of the molecule the reads came from, in that order. A contig that is nearly right is the worst
output this module can produce, since the map, the translations and the primers somebody orders
are all built on it.

Its first failure was the *test's* fault and worth writing down: a contig seeded on a reverse
read is written on the other strand, which is a correct answer about the same molecule. Nothing
in a pile of traces says which strand is "the" strand. The sweep now accepts either.

The two real ones:

**A contig with no read behind it.** A read of one base repeated — a poly-A tail, a tract of Ns,
a trace that failed — is long enough to seed a contig and then **cannot be aligned back to it**,
because every 12-mer of it is a repeat and `align.rs` makes a repeat vote for nothing. The
sequence stayed on screen with zero depth from end to end and a summary that called it one read
while saying in the same breath that the read had joined nothing. Sequence no read can be placed
on is not a contig, it is a leftover of how the contig was built, and it is now dropped. The
"nothing came out" sentence also gives the *reasons* now, since "too short to overlap" and
"would not place" are different news and one sentence covering both said neither.

**A circle read right round, duplicated in silence.** A walk that goes all the way round runs
back into where it started, and the join is then written twice: 4,502 bases of a 4,361-base
plasmid, 141 of them duplicated, handed over with nothing said. Ori still will not close the
circle — the same overlap at both ends is exactly what a direct repeat looks like, and the reads
cannot tell them apart — but staying quiet was the wrong half of that honesty.
`Contig::ends_repeat` measures the overlap with the same local alignment everything else here uses, the
summary offers both readings of it, and the duplicated stretch goes on the molecule as a
`repeat_region` labelled `same as the start`. The test asserts the measurement agrees with the
arithmetic (`repeat ≈ len − plasmid`) rather than merely being non-zero, and that an ordinary
two-read contig reports nothing of the kind.

### In the app (`drive61.py`)

It is on the **start screen**, beside opening a file and pasting bases, because those are the
ways a molecule gets into Ori and this is the third one. Every other route into sequencing needs
a construct already open, which is exactly what this case does not have.

What comes out is an ordinary construct, dirty and unsaved, named after the tube rather than
after one trace — `colonies::group`, the same rule the plate view uses, so `tube4_a.ab1`,
`tube4_b.ab1` and `tube4_c.ab1` make `tube4`.

Two things the browser check caught that no unit test would have:

- **A stray file named the construct.** A `notes.txt` sitting in the trace folder parses as a
  twenty-letter "read" (`dna::clean` keeps every letter), joins nothing — and still named the
  result, because its name sorted first in the grouping. The contig is now named out of **its
  own reads**, which is the only defensible rule: a sequence is named after what it was made of.
- **A disagreement is one base, and the feature list hides anything under 20 bp by default.** The
  one thing that must be seen would have sat behind a checkbox nobody had a reason to tick. So
  joining reads that disagree turns `show_small` on. This is the Gateway junction lesson from the
  day before, met again in a different place: an annotation nobody can see is not an annotation.

## Will anything be made from this? (2026-12-09)

`express.rs`, the question after the cloning worked and the western came back blank. Everything it
says is arithmetic on annotations the file already carries, so it needs no database, no catalogue
and nobody's licence: the parts are the CDS features, the promoters are the `regulatory` features,
and the answer is a translation and a distance.

Per coding part, worst first: nothing drives it on its own strand; the nearest promoter upstream
belongs to another gene; no start codon; a length that is not a whole number of codons; a stop
codon inside it; an annotated RBS at an impossible spacing; a part that reads on past its own end.
A molecule-wide line over the lot. Host from the codon-usage dropdown already in the pane, shared
with domestication — not a new control and **not inferred from the promoter's name**, because
"tac means *E. coli*" is promoter recognition and recognition is the thing `annotate.rs` is on
hold over.

### What it refuses to do, and what the data forced

**There is no distance cutoff, because the measurements say one cannot exist.** Nearest promoter
to CDS over the nine sample vectors: 0, 21, 34, 36, 41, 46, 66, 67, 83 and 118 bases for ten real
pairs — and **637** for the eGFP of `p316-IRES-GFP`, which is genuinely driven by its TDH3
promoter across an IRES. Any threshold admitting the 637 also admits `rop`'s 1,865, which is not
its promoter at all. So the gap is reported as the measurement it is, and **the intervening gene
does the discriminating**: P2 drives `tet` and not `rop` because `tet` is in the way, and nothing
coding sits between TDH3 and that eGFP. Same shape as `pcr.rs`'s annealing temperature — the third
feature now whose central constant turned out not to exist.

**"Nothing drives it" is two different claims and only one of them is safe.** The first draft had
one, and read "No promoter anywhere upstream on this strand — nothing transcribes it. An insert
cloned in the other way round looks exactly like this" over `bla` in a yeast shuttle vector, whose
promoter simply is not annotated. The split is `Undriven` versus `Unsaid`, and the evidence that
separates them is **a promoter on the other strand reading straight over the part** — which is
what a backwards insert is, and is found by running the same `driver` search with the strand turned
over, so there is no second rule and still no distance cutoff. `Undriven` is fatal and names its
promoter and gap; `Unsaid` says the file does not say and is not fatal.

**It does not invent a ribosome binding site**, and that was measured rather than assumed. A
Shine-Dalgarno search strict enough to mean anything flags pBR322's `tet` and pGEX's `lacIq`, both
real expressed genes — the two most familiar genes in Ori's own test data. When the file annotates
an RBS its *spacing* is checked (arithmetic: 4–14 bases, around the 5 and 7 that pBR322's two
annotated sites actually measure); when it does not, silence. Terminators go the same way for a
blunter reason: 2 of the 22 real files on disk carry one, so "no terminator annotated" is a fact
about GenBank files and not about this construct.

**The Kozak check was built, then deleted, and the test that replaced it holds it deleted.** The
rule was the one position the data seemed to support — a purine three bases before the start codon,
true of six real eukaryotic CDSs on disk. The seventh is `NeoR/KanR` on pTS2-mCherry: a C there,
and it is the marker those cells are *selected with*. A card that opens by doubting a working
selection marker is a card people switch off, and the module had already refused sequence
recognition over the RBS for exactly this reason. `no_real_eukaryotic_gene_is_doubted_for_its_start_context`
now asserts all seven come back clean and records why.

**The start codon rule is the host's.** `rop` on pBR322 and `lacIq` on pGEX-4T-1 both begin **GTG**.
An ATG-only rule calls two real bacterial genes broken, so `Host::prokaryote()` decides, and the
browser check drives the dropdown to prove it: in *E. coli* `rop` is ordinary, in a human cell it
will not be made, and switching back undoes it.

**Promoters are read in both spellings real files use**, which is only visible because real files
of both kinds are on disk: NCBI moved promoters to `regulatory` + `/regulatory_class` in 2015 and
35 of the samples' 37 are that, while the SnapGene-written Tol2kit vectors in `tools/refs` use the
bare `promoter` key. The test asserts one file of each, so the reader cannot pass by agreeing with
itself.

**The tag question is asked, not re-answered.** A part that does not end in a stop codon with
another part behind it is `fusion.rs`'s question, so `Problem::Broken` carries a `fusion::Fusion`
and its sentence. That is the whole second half of what this feature was scoped to do — the
pGEX case, where the MCS sits inside the GST CDS's last 48 bases — and it needed no new panel.

### What reading the output changed

The unit tests were green and the card was still wrong in three ways, all found by printing the
sentences for seven real files and reading them:

- **"bla reads as 287 residues 41 bases downstream of bla"**, and worse, "the nearest promoter
  upstream is bla, and bla sits between the two". Real files label a promoter with the gene it
  serves and nothing else. `promoter_name` adds the word when the label does not carry it.
- **"0 bases downstream of AmpR promoter"** for pLKO.1's `blaTEM`, where the two features abut.
  Now "immediately downstream of".
- **"nothing here stops it being made in Human"**. `in_host` says "a human cell", "a CHO cell",
  "Sf9 cells", "yeast".

`reads_as_english` asserts four of those sentences whole, because every one of these was a clause
that was individually true.

### Two mistakes in the tests themselves, both worth remembering

**Flipping only the annotation is not a backwards insert.** The first version of the
wrong-way-round test set `strand = Reverse` on a real gene and got "the annotated start is TCA" —
true of that molecule, and not the failure anybody means. A real backwards insert is a whole gene,
intact, pointing the wrong way: the fixture has to reverse-complement the **bases** too, and then
the only thing wrong with it is that nothing transcribes it.

**The off-by-one that came from the probe, not the code.** The gaps were first measured with a
throwaway Python script computing `cds_start - promoter_end` on 1-based GenBank coordinates, which
is one more than the number of bases between the two. Three tests were written against the
probe's number and failed against the right one. The probe's arithmetic is now in the module's own
documentation, corrected.

### Where it lives

A second fold in the "This molecule" card, beside the ordering check, for the reason written there:
expression is a property of the whole molecule and **there is no way to select one**, and an
always-on card of this size in that pane changes its height enough to cancel a click on a base.
Each part offers "Show it" and "Show the promoter"; an internal stop offers "Show the stop".
`drive65.py` checks that each selects exactly the bases it names, read back from the details pane's
own base counts.

The card's class is `express-verdict`, **not** `.verdict` — it borrows the CSS and not the name,
because `.verdict` means *the* answer to the question just asked and a page-wide selector must
never find two. `drive65.py` asserts `document.querySelectorAll('.verdict').length === 0` on a page
showing this card, which is the regression guard for the lesson that broke fourteen checks in
November.

The host dropdown was extracted into one `HostPicker` component rather than copied, since three
cards now turn on it.

516 core tests, 31 app tests, 65 browser scripts.

## Editing polish

Three things a trial user meets in the first ten minutes, done 2026-11-19 (`1214ca6`, `b62a738`,
`d9023f0`).

**A delete leaves a cursor where the bases were.** `Sel::Cursor(at)` is a point between bases,
not a selection of zero of them, and keeping those two apart is what makes it safe to have:
`resolve` gives a cursor no `Region`, so every path that reads a selection as DNA — Copy, Copy ⇄,
Copy protein, Save FASTA, the composition card, the map's wedge — sees nothing rather than an
empty range. `region_len` reads `start == end` as *the whole circle*, so a cursor modelled as a
zero-width region would have been a copy of the entire plasmid waiting to happen. The Edit menu's
two Copy items are gated on `has_bases`; Clear still takes a cursor, since putting it away is the
one thing you do to one.

Its details card offers the single thing a point can do — a box to type bases into and insert
there. No Replace, no Delete, no translation: there is nothing to apply them to.

On a circle, deleting the last bases leaves the cursor at base 1 rather than one past the end
(`cursor_after_edit`): those are the same place on a ring and only one of them is a position the
molecule has. A linear molecule does have an end, so there it stays at it. Drawn as a blinking
caret on a column boundary in the sequence view (`.seq-caret`, which honours
`prefers-reduced-motion`) and followed on screen like a selection, since it is where the next
thing typed will land.

**Clicking a residue selects that codon.** It used to select the whole CDS — the answer to a
question the feature bar directly under it already answers. `Feature::codon_at` lives in
`plasmid.rs` beside `codon_offset` for the reason that one is there: anything reading a feature's
codons has to agree where they begin. It returns a *region* of three top-strand bases rather than
a reading order, because on the reverse strand that is the same three bases read the other way,
and a region is what the rest of Ori can slice. A trailing partial codon returns `None` — those
bases are not translated, and numbering them would invent a residue. The label is the residue and
its number ("M1 of tet"), since three bases on their own look like any other three.

**A notice that is only a receipt goes by itself** after `NOTICE_SECONDS`. Most say what just
happened and the map already shows it. Two kinds wait to be dismissed, which is `notice_sticks`:
one reporting annotations **removed or trimmed**, because that is a consequence you cannot see in
what is left, and one reporting a **refusal**, because nothing happened and the reason is the
whole message. The timer carries a counter so a notice arriving mid-countdown isn't cleared by
the previous one's timer.

## Gotchas

- **A check that is not run is not a check.** On 2026-11-22 the whole `tools/e2e` suite was run
  together for the first time in a while and **seven scripts had been failing silently** —
  drive41, 42, 43, 45 and 48, each broken by a commit two days earlier that nobody re-ran them
  after; drive29, which needs `pywin32`; and drive38, which had never passed its second half.
  NOTES.md said all along that they passed. `python runall.py` runs the lot, so there is no
  longer an excuse; run the ones that touch what you changed before committing, and say in the
  commit which ones you ran.
- **`dx serve` does not watch a file that did not exist when it started.** Adding a new module
  (`tabs.rs`, 2026-11-30) and editing it changes nothing in the browser: no rebuild, no
  hot-reload line in its log, and checks that go on testing the old code and pass or fail for
  reasons that have nothing to do with the edit. Twenty minutes went into a "bug" that was
  already fixed. **Restart `dx serve` after adding a file**, and when a change seems to have had
  no effect at all, check its log for a `Build completed` line newer than the edit before
  believing anything the browser says.
- **Do not edit source while the suite runs.** `dx serve` watches the tree and rebuilds, and a
  rebuild mid-run fails whichever script is in flight for no reason to do with that script.
  Three "failures" in the first run were exactly this, and chasing them wasted the time the
  suite was meant to save.
- **Measure a browser element *after* scrolling it into view, not before.** drive38 took a
  bounding box and then scrolled, so it clicked stale coordinates — and only in the half of the
  check where the element was off screen, which is why it looked like a reverse-strand bug in
  Ori for three days. When a check accuses the app, confirm the app is wrong before believing
  it: `codon_at` was right for all 861 positions, which is what pointed at the script.
- **A layout shift between two states of one pane can cancel a click.** A new card in the details
  pane added some 275 px to the "nothing is selected" state and nothing to the selection state, so
  clicking a base swapped a tall card for a short one, the page shrank under the pointer between
  `mousedown` and `mouseup`, and the `mouseup` landed on the backdrop that clears selections — the
  base selected and then unselected itself, and `drive14.py` failed waiting for an Edit button. The
  click itself was innocent (`elementFromPoint` found the right `.dna`) and so was scroll depth
  (pBR322 scrolls further and works). **Before adding anything that is always on in that pane, ask
  what it does to the height of the other state.** Full account under "Will a vendor make this as
  written?".
- **Scope a selector to its pane.** One new card broke fourteen browser checks through selectors
  that reach across the whole page: `.verdict` in twelve of them (that class means *the* answer to
  the question somebody just asked, so the ordering card keeps its own `order-verdict` and only
  borrows the CSS), `.form-row input[type="number"]` in `drive52.py`, and `.order-fold summary`,
  which also matched a nested summary (`> summary`).
- **Inside a closed `<details>`, an element still has an `offsetParent` and a non-zero client
  rect** — a 42 px one, in the case that found this. "Is it in the DOM" and "is it shown" are
  different questions and only `checkVisibility()` answers the second.
- **Traces of one tube must share a name stem.** `colonies.rs` groups uploaded traces by
  everything before the **last underscore or dash** and judges each group as its own colony,
  replacing the single verdict with the plate when there is more than one. A script naming its
  reads `walk0f`, `walk1f` therefore uploads a plate of fourteen colonies, and every assertion
  about the verdict fails. Name them `pbr_w0f`. This is the app being right and the script being
  wrong, so fix the script.
- **A selector that is unique today will be shared tomorrow.** `.record-save` held one button
  when `drive42.py` was written and holds three now (download the record, add it to the history,
  search the library). Filter by the text of the one you mean.
- **A closed `<details>` only hides its contents if its `display` is the browser's own.**
  `.file-fragment` and `.paste-fragment` are grids, so a closed one laid its contents out and
  painted them over whatever followed — the donor picker sat on top of the Method controls.
  `details:not([open]) > *:not(summary) { display: none }` puts the behaviour back. The bug hid
  for as long as it did because the browser checks reached past the summary to the hidden file
  input instead of clicking it open, which is what `drive44.py` now does.
- **Killing `dx serve` mid-build corrupts the wasm incremental cache.** The next build fails with
  `rust-lld: undefined symbol: anon.…llvm.…` while a plain `cargo build` succeeds. Delete
  `target/wasm32-unknown-unknown/wasm-dev/incremental` and serve again. Happened twice in one
  session; it is the restart, not the code.
- **Nothing is ever written to C:.** The user's rule, recorded in `D:\RUST BIO\CLAUDE.md`
  (outside the repo, loaded every session): no prototyping, temp files, test data, saves or
  deletions on C:, only under `D:\RUST BIO`. Run commands with `TEMP`, `TMP`, `TMPDIR` set to
  `D:\RUST BIO\scratch\tmp` and `UV_CACHE_DIR` to `D:\RUST BIO\scratch\uv-cache`. The browser
  checks import `tools/e2e/ondrive.py` first, which sets those for the script and everything it
  starts, launches the desktop app with `LOCALAPPDATA` on D: (that is where WebView2 puts its
  profile — by default `C:\Users\…\AppData\Local\ori-app`), and refuses to run if any of it
  resolves to C:. The Rust unit tests write under `target/test-scratch`. **One thing we can't
  move:** the WebView2 runtime itself occasionally drops an empty GUID-named `.tmp` in the C:
  temp folder while the desktop app starts, and deletes it again within seconds; it ignores the
  environment. Measured, not assumed: an idle machine produced none, app launches produced one
  in roughly one in five.

- **A sample is not a guarantee of annotations.** `samples/pUC19.gb` carries nothing but
  `source`, so it renders a perfectly correct map with no features on it. A browser check that
  waits for `path.feature` on that page times out with nothing wrong and nothing in the console;
  wait for `.seqinfo` instead. `pBR322.gb` is the annotated one.
- **Don't launch the app with `cmd /c start`.** `start` hands the new process a show-window
  flag taken from the console it inherits, and from a non-interactive shell that came out as
  *maximised*: the window opened at 2576x1408 instead of 1440x900, which looked like
  `fit_window` misjudging the screen. It wasn't — run the exe directly (`nohup ./ori-plasmid.exe &`)
  and it opens at 1456x939 (1440x900 plus its frame). The machine has three monitors, two of them
  portrait (1080x1920, 480x1280), so that was the obvious suspect; `current_monitor()` reported the
  2560x1440 primary and `screen_holds_window` returned true, which is what ruled it out.
- **A stale `ori-plasmid.exe` will answer for a new one.** WebView2's debugging port belongs to
  whichever process opened it first, so a desktop run that died before killing its app leaves
  the *next* run connecting to the old process — on the old data folder — while every file check
  looks at the new, empty one. It surfaced as a footnote naming a folder from the previous run.
  `drive27.py` now refuses to start if the port is taken and kills what it launched however it
  exits.
- **The side pane only exists with a construct open.** On a fresh start there is no Library tab
  to click, so a check that wants the library has to open something first.
- **The dev server's page is not the product's page.** `dx serve` wraps the app in a shell of its
  own — an `@import` of the Inter font from Google, inline toast scripts — that the release build
  does not have. Anything that asks "what does Ori load?" has to be asked of the release build, or
  it measures dx. `drive26.py` serves `target/dx/ori/release/web/public` itself for that reason.
- **`drive22.py` needs `--with biopython`.** Without it the script still runs, reports
  `"biopython": "biopython not installed"`, and `primer_site_is_right` comes back `false` —
  which reads like a regression and is not one.
- **Hot-reloaded rsx is not in the built app.** `dx serve` patches the *running* page over its
  websocket, but a Playwright run navigates to a fresh page and is served the last full **build**.
  So an rsx-only change — a reworded lede, a new class — appears simply not to have happened, and
  the driver reports the old string with no error anywhere. Restart `dx serve` (or press `r`)
  before a browser check that depends on text you have just changed. The log says `Hotreloading:`
  rather than `Build completed`, which is the tell.
- **`Feature::label` is derived, not stored.** It is filled in from the `/label` qualifier when a
  file is read (`plasmid::feature_label`) and is never written out on its own, so a `Feature`
  built in code without that qualifier silently loses its name the first time it is saved. A
  round-trip test is what caught it.
- **A `match` on `self.x.write()` holds the borrow for the whole statement**, so no arm can read
  `self` back. Bind the result first. `library_merge` needs to read the library back to snapshot
  what went in, and this is why it does so in two steps.
- **`document::eval(...).join()` reads the script's `return` value, not what `dioxus.send` sends.**
  The library's startup read used `dioxus.send`, so it came back as an empty string every time:
  the library looked empty after every reload, and the next change then saved that emptiness over
  the real thing. Where a script answers a question, `return` the answer. Where it answers
  *after* receiving something (`download_bytes`), the send/recv channel is the right one.
- **The side pane is a fixed 450px and clips rather than scrolls** (`overflow: hidden`). A table
  or a tab bar that doesn't fit doesn't get a scrollbar — it loses its leftmost column, or its
  last tab, silently and only on screen. The first library table had an "Open" button per row
  and did exactly that. `drive23.py` measures `scrollWidth - clientWidth` and the last tab's
  right edge rather than trusting a screenshot, since the markup was perfectly correct either way.
- **An exporter needs a round trip through a reader that isn't ours.** The unit tests for the
  `.dna` writer read its output back with Ori's own reader, which can only prove the writer
  agrees with the reader — the pair could be wrong together and silent about it. Biopython
  reading the same bytes (`drive22.py`, `tools/snapgene_check.py` in the other direction) is what
  makes the claim mean anything. Same lesson as the map export: check the artifact, with
  something that didn't produce it.
- **A panel's own state outlives the molecule it describes.** `ori.open()` clears the fields on
  `Ori`, but a `use_signal` inside a panel is untouched, and the panel isn't remounted on load
  (`doc` keys the map, not the tabs). The sequencing walk showed the previous plasmid's primers
  over a newly opened sequence until a `use_effect` on `ori.doc` cleared it. The Assembly tab's
  donor file is the same shape of thing. If a panel caches something derived from the sequence,
  it needs that effect.
- **A state change made *beside* the plasmid doesn't get undone with it.** `undo`/`redo` restore
  `ori.plasmid` and nothing else, so `set_topology`'s second half — pointing `linear_view` at the
  new topology — survived an undo: the molecule came back circular while the map stayed a straight
  line, the title bar and the map disagreed, and the undo read as a no-op. `follow_topology` now
  moves the view with an undo, but *only* when that step changed the topology, since the map's ◯/—
  toggle is a deliberate override that an unrelated undo must not tidy away. If you add another
  signal that an `edit`/`mutate`/`annotate` caller sets alongside the plasmid, it needs the same
  treatment or it will have the same bug. (`ori.dirty` is no longer an exception: it is recomputed from the
  molecule itself — see the section on what "edited" means.)
- **An rsx format string can't hold an expression.** `"{if x { \"a\" } else { \"b\" }}"` is a parse
  error from the macro, not a type error, and the message points at the whole string. Compute the
  value into a binding above the `rsx!` and interpolate that.
- **Hooks before early returns.** A component that does `let Some(p) = ... else { return }` before
  a `use_signal` changes its hook order the first time that branch is taken. The existing panels
  get away with it because the workspace only renders them when a plasmid is loaded; new ones
  shouldn't rely on that — put every hook at the top.
- **Rewriting a whole feature through `replace` deletes it.** An edit that covers a feature
  entirely removes the annotation, so replacing a CDS with its optimised codons would delete the
  very CDS being optimised. `Plasmid::substitute` is the primitive for same-length changes.
- **Map a gene's own offsets back with `Plasmid::feature_positions`.** It gives the top-strand
  position of each base in the order `feature_seq` reads them, so a reverse gene's codons land
  back to front; the bases still need complementing, which is the caller's job. Doing this
  arithmetic inline is how you get something that works on forward genes and is silently wrong on
  reverse ones.
- **Adding a control re-points the browser tests at the wrong element.** This has now happened
  three times: the circle/line toggle shifting `.zoom-controls` indices, and in one session the
  details card's composition block putting a `.stats` ahead of the assembly panel's product line
  (drive5, drive8 and drive11 silently read base counts as fragment sizes) and its two pickers
  making `.form-row select` ambiguous enough to throw. Scope e2e selectors to a pane
  (`.panel .stats`, `.details .form-row`), and when you add a control to a card, grep the scripts
  for the class you just reused. The fourth instance was reusing `paste-fragment` on a *file*
  fragment block purely to borrow its styling, which broke four scripts at once; the fix belonged
  in the app (its own class, both names in the stylesheet) rather than in the selectors, because
  the shared class was making the markup lie about what the block was. A new file input also makes
  `input[type=file]` ambiguous — name the pane.
- **A taller card scrolls the map out from under a drag.** Playwright auto-scrolls the *button* it
  clicks into view, so clicking in the details card can push the map partly above the fold; a point
  computed from the live `getScreenCTM` then lands on the sticky topbar and the drag selects
  nothing. Both drag helpers call `scroll_into_view_if_needed` on the map first. Same family as the
  sequence-view note below.
- **`dx serve` hot-reloads rsx only.** Add a Rust item — a method on `Ori`, a new component — and
  the log says `Hotreloading: \src\main.rs` and the browser keeps running the old code, so a
  browser test passes or fails against a build that doesn't contain the change. Kill `dx` and
  restart it (`Build completed successfully … launching app` in the log is the real thing). This
  has now wasted an afternoon twice.
- **Don't edit app files while a browser test is running**, for the same reason in reverse: the
  rebuild reloads the page mid-test and the run fails in a way that looks like a regression.
  `drive10` "lost" all its rescue offers that way; it passed untouched.
- `tools/e2e/*.py` call `asyncio.run(main())` at import, so one script can't import a helper from
  another — copy the helper and say where it came from (`base_xy` in `drive14.py`).
- The junction-shifting block and the rescue block are both `.rescues`; the shifts one also has
  `.shifts`. An e2e selector for the offers wants `.rescues:not(.shifts)`, or it waits on the
  wrong block and reads "Move junction" rows as model offers.
- Measure font metrics with `onresize`, not once in `onmounted`: the stylesheet can apply after mount, which gave a 1.4x-too-wide `--cw`.
- Playwright `mouse.click` doesn't scroll. Scroll the sequence view into view before clicking bases.
- Playwright `inner_text()` fails on SVG nodes ("not an HTMLElement"); use `text_content()`.
- In Dioxus, a `<select>` needs `selected` on the matching `option`. Setting only `value` on the
  select leaves the first option showing, so the control silently lies about the chosen value.
- In this Windows setup, bash heredocs that contain quotes or `\n` break. Write scripts to a file and run them instead.
- gb-io keeps line breaks inside multi-line qualifiers. `clean_qualifier` in `plasmid.rs` normalises them. Without that, GenBank export doesn't re-import.
- pBR322 has both a gene and a CDS named `tet`. Anything that lists features by label should de-duplicate.
- The map's height is capped, so the SVG element is often a different shape from its viewBox and
  the browser scales the drawing to fit and centres it. Pointer maths has to undo that (`fit()`
  in `map.rs`); assuming the viewBox fills the element puts every click in the wrong place.
- Don't size the map card with `width: fit-content` on the frame and `max-width: 100%` on the
  SVG: that's circular and the browser collapses the whole map to 2px. The frame's width is
  computed from the height cap and the viewBox's aspect ratio instead, passed in as `--vbh`.
- quick-xml emits `&lt;` and friends as their own `Event::GeneralRef`, which splits the text
  around them. Element text has to be accumulated across events, or you get only the first piece.
- The browser tests reach the map's reset-zoom button with `.last`, not an index: adding the
  circle/line toggle to `.zoom-controls` shifted the indices, and the tests silently started
  clicking "zoom out" and asserting on its label instead.
- Playwright won't click a feature arc by its locator: an arc's bounding-box centre falls off
  the arc and onto the invisible `select-ring` band, so it reports the click as intercepted.
  Real clicks are fine (the shapes paint over that band). Aim at a point on the arc instead —
  `drive2.py` steps inward from `getPointAtLength`.
- In the Assembly panel the fragments table and the junctions table are both `table.list`, so an
  e2e selector for one picks up the other. `drive8.py` filters the rows by " bp ".
- `text-overflow: ellipsis` doesn't change `inner_text()`, so truncating a name in CSS doesn't
  break the browser tests that read it. It needs a `max-width` on the cell to work in a table.
- Playwright: the file input is hidden behind a styled label, and the welcome screen has a second
  one. Use `.first` and `set_input_files` (which works on a hidden input) rather than waiting for
  it to be visible.


