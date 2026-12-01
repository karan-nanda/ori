# Ori

A plasmid editor that answers the question instead of drawing the picture.

Ori opens your constructs, designs the cloning, reads the sequencing back and tells you whether
what came out of the tube is what you meant to build — as a sentence, with its evidence, not as an
alignment to squint at. It runs as a desktop app and as a web page from the same codebase, written
in Rust and compiled to WebAssembly with [Dioxus](https://dioxuslabs.com).

**Nothing leaves the machine.** There is no server, no account and no upload. Every sequence is
parsed and analysed locally, and the web build enforces it with a Content-Security-Policy that
admits the page's own origin and nothing else — including the protein model, which ships with the
app. That is a property of the build, not a promise in a document; see
[SECURITY.md](SECURITY.md).

![The circular map of pBR322, with its features, restriction sites and sequence view](docs/screenshots/map.png)

## What it is for

Most plasmid tools show you a map and leave the judgement to you. Ori is built around the handful
of judgements that actually take the time, and each one is a verdict with the reasoning attached:

| The question | What Ori answers |
|---|---|
| **Is my construct right?** | Reads `.ab1` traces and says *confirmed*, *differs* or *not fully read*, naming every stretch nobody sequenced. Clicking a difference draws the peaks from each read that witnessed it. |
| **Which colony do I pick?** | Judges a whole plate at once, groups the traces by name and names the one to pick — including when the answer is "none of them". A colony read right through with a silent change outranks a half-read clean one, deliberately. |
| **What is actually in this tube?** | When a construct is not what its label says, it is usually something else on the same bench, so Ori names which one, out of your own library, from a sequence or from the traces. |
| **What is this, if there is no file for it?** | Joins overlapping `.ab1` or FASTA reads into the sequence they came from, with no reference at all — and puts the weaknesses on the molecule: where each read sat, every stretch only one read reached, and every base the reads disagreed about. A contig is not a verified sequence, and Ori never lets it look like one. |
| **Are these two the same molecule?** | A circular plasmid has no first base, so a diff reports thousands of differences for a molecule that is identical. Ori answers "the same molecule, written from a different start point" instead. |
| **What will this PCR make?** | Every product the pair makes, the band sizes, and which primer anneals twice when you get two bands. |
| **Which digest tells these apart?** | Judged as a *gel*: bands under 4% of the gel apart are one band, a doublet is one band, and an uncut lane ranks last, because an empty lane is also what a failed digest looks like. |
| **Will a vendor make this as written?** | The GC windows, homopolymers and repeats that hold a synthesis order up, printed with the numbers it applied — no vendor is named, because their limits differ and move. |

## Cloning

Six methods, all of which build the real product — annotations and all — rather than a nameless
circle:

- **Restriction cloning.** Which ends join (same overhang *and* same direction: KpnI's 3′ `GTAC`
  and Acc65I's 5′ `GTAC` do not), which way round the insert goes, and whether the vector
  re-closes empty. Nothing is special-cased per enzyme: whether a site survives is read off the
  product.
- **Gibson** and **Golden Gate**, with primer design, overhang-clash detection and domestication
  of internal sites.
- **In-Fusion**: open the vector with any single enzyme and amplify the insert with two primers
  that copy the cut ends. Nothing has to match between the two molecules.
- **TA**: a PCR product straight in, on the single A that Taq leaves. Never directional, so Ori
  names the digest that tells the two orientations apart instead of pretending otherwise — and
  says plainly that a proofreading polymerase leaves no A, which is how TA usually fails.
- **Gateway**: site-specific recombination, BP and LR, with no enzyme that cuts DNA at all. Ori
  holds no `att` sequences — it reads the sites off the annotations your vector file already
  carries, and finds the crossover by looking for the stretch the two partners share. So a site
  a supplier revises still works, and a mislabelled one fails loudly instead of quietly building
  the wrong molecule. It checks the selection too: if the `ccdB` cassette would end up on the
  product rather than the by-product, nothing will grow, and it says so before you set the
  reaction up.

![In-Fusion: the verdict, the warning about re-closing, and the two primers with their tails highlighted](docs/screenshots/infusion.png)

The warnings are the point. A vector opened with one enzyme has two compatible ends, so it says so
— that is what the plate will look like, and it is the honest cost of the simplest way to open a
vector.

## Everything else

- **Open** GenBank, FASTA, SnapGene `.dna` or pasted raw sequence; **export** GenBank, FASTA and
  `.dna` with primer binding sites.
- **Several constructs open at once**, each tab with its own selection, undo history and unsaved
  state. Any unsaved tab warns before the window closes, whether or not you are looking at it.
- **Circular and linear maps**, features in lanes by strand, collision-free labels, wheel zoom and
  drag to pan at 60 fps.
- **603 restriction enzymes** from REBASE, found on both strands and through the origin, with
  unique cutters highlighted.
- **Virtual digest and gel** against the NEB 1 kb ladder.
- **Primers**: Tm by SantaLucia nearest-neighbour (checked against Biopython by
  `tools/tm_check.py`), hairpin and dimer checks, binding sites tolerant of 5′ tails, and a
  sequencing walk that counts the primers already on the file as free coverage.
- **ORFs** in six frames, circular-aware; codon optimisation and silent-mutation rescues.
- **Editing** that keeps annotations on the bases they describe: an edit inside a gene keeps it, an
  edit over it removes it, an edit at an edge trims it — and you are told which.
- **Naming the parts of an unannotated file**, by matching it against constructs in your own
  library — no built-in catalogue, deliberately (see below). Each part is reported as a
  measurement with its source, `bla — 100% of pBR322 3293..4153`, never as a bare label, and
  the provenance is written into the annotation so it survives being saved and sent on.
- **A library, a history and team sync**, all as ordinary files on a drive you already back up. The
  history says who changed what and when, with Restore; two people converge on one file with no
  server and no account.

![The digest table and the simulated gel beside it](docs/screenshots/digest.png)

## Run it

```sh
cargo install dioxus-cli --version 0.7.10 --locked   # once
python tools/fetch_protein_model.py                  # ~55 MB, not in the repo

dx serve --package ori-app --platform web --port 8080    # http://localhost:8080
dx serve --package ori-app --platform desktop            # native window
dx bundle --package ori-app --platform web --release     # static site in dist/
python tools/build_installer.py                          # Windows .msi
```

Try it without a file: nine starter constructs on the start screen, each a different job —
`?sample=puc19`, `?sample=pbr322`, `?sample=pgex-4t-1` (GST fusion), `?sample=pts2-mcherry`
(mammalian), `?sample=plko.1-puro` (shRNA knockdown), `?sample=pacyc184` (a second plasmid for
the same cell), `?sample=p316-ires-gfp` (yeast), `?sample=pcamh-uc9v3` (CRISPR), `?sample=m13ko7`
(phage display). All nine are NCBI records, which carry no restrictions on reuse.

## Tests

```sh
cargo test -p ori-core                      # 502 unit tests
cargo test -p ori-app --no-default-features   # 31 tests
cd tools/e2e && uv run --no-project --with playwright --with biopython python runall.py
```

The browser suite drives the real app through 64 scripts. Two habits are deliberate, and both have
earned their keep:

- **Anything Ori writes is read back by something that is not Ori.** Cross-checking against
  Biopython found three bugs in the `.ab1` reader that Ori's own tests could not, and revealed that
  Biopython could not read *any* GenBank file Ori had ever written.
- **Prose is asserted whole, against real data.** Several modules have a `reads_as_english` test
  that checks the sentence rather than the numbers in it, because the numbers have more than once
  been right inside a sentence that was wrong — 4,360 of 4,361 bases once printed as "100%".

## Layout

| crate | role |
|---|---|
| `ori-core` | All the biology: file formats, edits, enzymes, primers, assembly, verification, comparison. No UI — usable from a CLI or a server. |
| `ori-app` | The Dioxus interface: map, panels, gel, desktop shell. |

Coordinates are 0-based half-open internally and shown 1-based. Cut-site numbers are the bases
before the top-strand cut, as SnapGene counts them. Comments and UI copy are British English;
identifiers are American.

## Where it stands

Ori is early and openly so. The analysis is well tested, the interface is young, and it has not
been through anyone's IT review yet. What is deliberately missing:

- **Auto-annotation against a public catalogue of parts** is not built, and the reason is
  licensing rather than engineering: the one compiled library of named parts descends from a
  commercial product's curation and ships from a GPL-3.0 repository with no separate statement,
  which cannot go into an MIT-licensed app. Ori does the half that needs nobody's permission
  instead, and names parts out of your own library. If you want `AmpR` recognised in a file with
  no relatives on your bench, Ori will not do it yet.
- **No code signing yet**, so Windows will warn on the installer.
- **The audit trail's "who" is a name you type**, which Ori verifies against nothing. For a
  regulated team that is a label, not evidence. Making it evidence means signing revisions, which
  means keys, which means the first server Ori has ever needed — and the end of "nothing leaves the
  building". That trade is written down rather than quietly made.

## Licence

MIT — see [LICENSE](LICENSE).
