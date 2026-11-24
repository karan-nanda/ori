# Ori

A free, open-source plasmid map viewer and cloning toolkit that runs entirely in the browser.
Written in Rust and compiled to WebAssembly with [Dioxus](https://dioxuslabs.com), so the same code can ship as a desktop app.

Sequences never leave your machine: parsing and analysis run locally in WebAssembly.

## Features

- Open **GenBank**, **FASTA** or pasted raw sequence (drag-and-drop anywhere)
- **Circular map**: features stacked in lanes by strand, arrowheads, collision-free labels, position ruler
- **Fluid interaction**: wheel zoom at the cursor, drag to pan, eased transitions, hover tooltips, map ↔ list hover linking; holds 60 fps (measured with Playwright: 0 dropped frames while zooming and panning). Respects `prefers-reduced-motion`.
- **Restriction sites**: 52 common NEB enzymes, including Type IIS (BsaI, BsmBI, BbsI, SapI) found on both strands; unique cutters highlighted
- **ORF finder**: six frames, circular-aware (ORFs through the origin), adjustable minimum length
- **Primers**: Tm (SantaLucia 1998 nearest-neighbour; matches Biopython to 0.05 °C), binding-site search tolerant of 5′ tails, automatic PCR primer design for any region
- **Virtual digest + gel**: fragment table and simulated 1% agarose gel against the NEB 1 kb ladder
- **Editing**: insert, replace, delete or reverse-complement any selection; annotations stay on the bases they describe (edits inside a gene keep it, edits over it remove it, edits at an edge trim it, and you are told which). Add, rename or remove features. Undo/redo (Ctrl+Z / Ctrl+Shift+Z), unsaved-changes warning.
- **Export**: GenBank (Ctrl+S) and FASTA; exported GenBank re-imports identically (tested on pBR322)
- Details panel with sequence, protein translation, qualifiers, copy buttons

Demo links: `?sample=puc19`, `?sample=pbr322`.

## Run

```sh
cargo install dioxus-cli --version 0.7.10 --locked   # once
cd ori-app
dx serve --platform web          # http://localhost:8080
dx bundle --platform web --release   # static site in dist/, host anywhere
dx serve --platform desktop      # native desktop window (needs the `desktop` feature)
```

Tests (core algorithms are validated against real plasmids and Biopython):

```sh
cargo test -p ori-core
cargo test -p ori-app --no-default-features
```

## Layout

| crate | role |
|---|---|
| `ori-core` | all biology: GenBank/FASTA loading and export, annotation-preserving edits, enzymes, ORFs, Tm + primer design, digests, gel model. No UI; reusable from a CLI or server. |
| `ori-app` | Dioxus UI: map SVG, panels, gel rendering |

Coordinates are 0-based half-open internally and shown 1-based to users. Cut-site numbers on the map are the number of bases before the top-strand cut (SnapGene convention).

## Where it stands

Free options already exist (SnapGene Viewer, Benchling for academics, ApE). Ori's angle: no install, no account, nothing uploaded, open source, fast.

## Security

[SECURITY.md](SECURITY.md) answers what a buyer's security review asks: where data lives, what leaves the machine (nothing — enforced by a Content-Security-Policy, not promised), what the audit trail does and does not prove, and the three things still open. MIT licensed ([LICENSE](LICENSE)).

## Roadmap

- [ ] **Auto-annotate common features** (AmpR, ori, lacZα, promoters, tags…). Many public GenBank files ship unannotated (NCBI's pUC19 record has none). This is the biggest gap.
- [ ] Linear sequence view with click-and-drag selection
- [x] Editing (insert/delete/replace) with feature coordinates kept in sync; GenBank export
- [ ] Gibson / Golden Gate assembly simulation and primer design with overlaps
- [ ] SnapGene `.dna` import
- [ ] Linear map for linear sequences
